// One workgroup per independent conformer. Each lane owns one atom and its
// portion of the L-BFGS vectors. The last lanes pad the reduction to a power of two.
const WIDTH = __WIDTH__u;
struct Options {
    n: u32, steps: u32, history: u32, pad: u32,
    tolerance: f32, displacement: f32, cutoff: f32, switch_at: f32,
}
struct Term { ids: vec4u, p: vec4f }
struct Atom { begin: u32, end: u32, diagonal: f32, movable: u32 }
struct State { pos: vec4f, gradient: vec4f }
struct Correction { s: vec4f, y: vec4f }
@group(0) @binding(0) var<uniform> opt: Options;
@group(0) @binding(1) var<storage, read> atoms: array<Atom>;
@group(0) @binding(2) var<storage, read> terms: array<Term>;
@group(0) @binding(3) var<storage, read> pairs: array<vec4f>;
@group(0) @binding(4) var<storage, read_write> state: array<State>;
@group(0) @binding(5) var<storage, read_write> memory: array<Correction>;
var<workgroup> xyz: array<vec3f, WIDTH>;
var<workgroup> partials: array<vec4f, WIDTH>;

// Sum the first three fields and take the maximum of the fourth. All lanes
// must see the same line-search decisions, including the inactive padding.
fn reduce(i: u32, value: vec4f) -> vec4f {
    partials[i] = value;
    workgroupBarrier();
    for (var k = WIDTH/2u; k > 0u; k >>= 1u) {
        if i < k {
            let a = partials[i];
            let b = partials[i+k];
            partials[i] = vec4f(a.xyz + b.xyz, max(a.w, b.w));
        }
        workgroupBarrier();
    }
    return workgroupUniformLoad(&partials[0]);
}

fn valid(x: f32) -> bool {
    return (bitcast<u32>(x) & 0x7f800000u) != 0x7f800000u;
}

// Return gradient and the lane's share of energy. Each lane visits the
// terms incident on that atom. No floating-point atomics are needed.
// The formulas follow the CPU reference in energy.rs and nonbonded.rs.
// See Cornell et al., JACS 117 (1995), eq. 1, and assets/amber/NONBONDED.md
// for the switched LJ and shifted-force Coulomb expressions.
fn evaluate(i: u32, pos: vec3f) -> vec4f {
    xyz[i] = pos;
    workgroupBarrier();
    if i >= opt.n { return vec4f(0.0); }
    let atom = atoms[i];
    var g = vec3f(0.0);
    var e = 0.0;
    let invalid = vec4f(0.0, 0.0, 0.0, 1e35);
    for (var t = atom.begin; t < atom.end; t++) {
        let term = terms[t];
        let id = term.ids;
        let p = term.p;
        let u = xyz[id.x] - xyz[id.y];
        let uu = dot(u, u);
        if p.w == 2.0 {
            if uu < 1e-24 { return invalid; }
            let r = sqrt(uu);
            let d = r - p.y;
            e += 0.5*p.x*d*d;
            g += select(-1.0, 1.0, i == id.x) * (2.0*p.x*d/r) * u;
        } else if p.w == 3.0 {
            let v = xyz[id.z] - xyz[id.y];
            let vv = dot(v, v);
            if min(uu, vv) < 1e-24 { return invalid; }
            let inv = inverseSqrt(uu*vv);
            let cosine = clamp(dot(u, v)*inv, -1.0, 1.0);
            let sine = length(cross(u,v))*inv;
            let d = atan2(sine,cosine) - p.y;
            e += (p.x/3.0)*d*d;
            if sine < 1e-12 {
                if abs(d) > 1e-6 { return invalid; }
                continue;
            }
            let a = u*(cosine/uu) - v*inv;
            let c = v*(cosine/vv) - u*inv;
            let vgrad = select(select(-a-c, c, i == id.z), a, i == id.x);
            g += (2.0*p.x*d/sine)*vgrad;
        } else {
            let b1 = -u;
            let b2 = xyz[id.z] - xyz[id.y];
            let b3 = xyz[id.w] - xyz[id.z];
            let n1 = cross(b1,b2);
            let n2 = cross(b2,b3);
            let bb = dot(b2,b2);
            let aa = dot(n1,n1);
            let cc = dot(n2,n2);
            if min(aa,cc) < 1e-28 || bb < 1e-24 { return invalid; }
            let r = sqrt(bb);
            let phi = atan2(r*dot(b1,n2), dot(n1,n2));
            let arg = p.z*phi-p.y;
            e += 0.25*p.x*(1.0+cos(arg));
            let a = n1*(-r/aa);
            let d = n2*(r/cc);
            let h = a*(dot(b1,b2)/bb) - d*(dot(b3,b2)/bb);
            let vgrad = select(select(select(h-d,d,i==id.w),-a-h,i==id.y),a,i==id.x);
            g -= (p.x*p.z*sin(arg))*vgrad;
        }
    }

    let rc = opt.cutoff;
    let inv_rc = 1.0/rc;
    for (var j = 0u; j < opt.n; j++) {
        let pair = pairs[j*opt.n+i];
        let delta = pos-xyz[j];
        let r2 = dot(delta,delta);
        let ordinary = pair.w > 0.0;
        if pair.w == 0.0 || (ordinary && r2 >= rc*rc) { continue; }
        if r2 < 1e-24 { return invalid; }
        let inv = inverseSqrt(r2);
        let r = r2*inv;
        let q = pair.x*inv;
        let q2 = q*q;
        let q6 = q2*q2*q2;
        let lj = pair.y*q6*(q6-2.0);
        let ljf = 12.0*pair.y*q6*(q6-1.0)*inv;
        var sw = 1.0;
        var ds = 0.0;
        var coul = pair.z*inv;
        var cf = coul*inv;
        if ordinary {
            let width = rc-opt.switch_at;
            let x = clamp((r-opt.switch_at)/width,0.0,1.0);
            sw = 1.0 + x*x*x*(-10.0+x*(15.0-6.0*x));
            ds = -30.0*x*x*(1.0-x)*(1.0-x)/width;
            coul += pair.z*((r-rc)*inv_rc-1.0)*inv_rc;
            cf -= pair.z*inv_rc*inv_rc;
        }
        e += 0.5*(sw*lj+coul);
        g -= delta*((sw*ljf-ds*lj+cf)*inv);
    }
    if !valid(e) || !valid(dot(g,g)) { return invalid; }
    return vec4f(select(vec3f(0.0),g,atom.movable!=0u),e);
}

@compute @workgroup_size(WIDTH)
fn minimize(@builtin(workgroup_id) group: vec3u, @builtin(local_invocation_index) i: u32) {
    let base = group.x*(opt.n+1u);
    let at = base+i;
    let hist = group.x*opt.history*opt.n+i;
    var x = vec3f(0.0);
    var weight = 1.0;
    if i < opt.n {
        x = state[at].pos.xyz;
        weight = atoms[i].diagonal;
    }
    var v = evaluate(i,x);
    let initial = reduce(i,vec4f(v.w,0.0,0.0,dot(v.xyz,v.xyz)));
    var energy = initial.x;
    var force2 = initial.w;
    var count = 0u;
    var head = 0u;
    var scale = 1.0;
    var steps = 0u;
    var trials = 1u;
    var skipped = 0u;
    var reason = 1u;
    if !valid(energy) || energy >= 1e34 { reason = 3u; }
    while reason == 1u {
        if force2 <= opt.tolerance*opt.tolerance { reason=0u; break; }
        if steps >= opt.steps { break; }

        // L-BFGS two-loop recursion (Nocedal & Wright, Numerical Optimization,
        // 2nd edition, Algorithm 7.4), with the CPU bond stiffness diagonal.
        var d = v.xyz;
        for (var k=0u; k<count; k++) {
            let slot = (head + opt.history - k - 1u) % opt.history;
            let idx = hist+slot*opt.n;
            var pair: Correction;
            if i<opt.n { pair=memory[idx]; }
            let alpha = pair.s.w * reduce(i,vec4f(dot(pair.s.xyz,d),0.0,0.0,0.0)).x;
            d -= alpha*pair.y.xyz;
            if i<opt.n { memory[idx].y.w = alpha; }
        }
        d *= scale*weight;
        for (var k=0u; k<count; k++) {
            let slot = (head + opt.history - count + k) % opt.history;
            let idx = hist+slot*opt.n;
            var pair: Correction;
            if i<opt.n { pair=memory[idx]; }
            let beta = pair.s.w * reduce(i,vec4f(dot(pair.y.xyz,d),0.0,0.0,0.0)).x;
            d += (pair.y.w-beta)*pair.s.xyz;
        }
        d = -d;
        var accepted = false;
        var next = v;
        var trial = x;
        for (var attempt=0u; attempt<2u; attempt++) {
            if attempt==1u { d = -v.xyz; count=0u; scale=1.0; }
            let descent = reduce(i,vec4f(dot(v.xyz,d),0.0,0.0,dot(d,d)));
            let slope = descent.x;
            if !valid(slope) || slope>=0.0 || !valid(descent.w) { continue; }
            let cap = opt.displacement/sqrt(descent.w);
            var alpha = min(cap,1.0);
            var lo = 0.0;
            var hi = 0.0;
            // Weak Wolfe conditions with a displacement cap (Nocedal &
            // Wright, eqs. 3.6a,b). Same fallback as minimize.rs.
            for (var line=0u; line<40u; line++) {
                trial = x+alpha*d;
                next = evaluate(i,trial);
                trials++;
                let result = reduce(i,vec4f(next.w,dot(next.xyz,d),select(0.0,1.0,any(x!=trial)),dot(next.xyz,next.xyz)));
                if result.z==0.0 { break; }
                if valid(result.x) && result.x<energy && result.x <= energy + 1e-4*alpha*slope {
                    if alpha==cap || result.y>=0.9*slope {
                        energy = result.x;
                        force2 = result.w;
                        accepted = true;
                        break;
                    }
                    lo = alpha;
                    alpha = select(min(2.0*alpha,cap),0.5*(lo+hi),hi>0.0);
                } else {
                    hi = alpha;
                    alpha = 0.5*(lo+hi);
                }
            }
            if accepted { break; }
        }
        if !accepted { reason=2u; break; }
        let s = trial-x;
        let y = next.xyz-v.xyz;
        let metric = reduce(i,vec4f(dot(s,y),weight*dot(y,y),dot(s,s),0.0));
        let sy = metric.x;
        let gamma = sy/metric.y;
        let rho = 1.0/sy;
        let yy = reduce(i,vec4f(dot(y,y),0.0,0.0,0.0)).x;
        if sy > 1e-10*sqrt(metric.z)*sqrt(yy) && valid(gamma) && gamma>0.0 && valid(rho) {
            if i < opt.n { memory[hist+head*opt.n] = Correction(vec4f(s,rho),vec4f(y,0.0)); }
            head=(head+1u)%opt.history;
            count=min(count+1u,opt.history);
            scale=gamma;
        } else { skipped++; }
        x=trial;
        v=next;
        steps++;
    }
    if i<opt.n { state[at] = State(vec4f(x,0.0), v); }
    if i==0u {
        state[base+opt.n] = State(vec4f(initial.x,energy,sqrt(force2),f32(reason)),
                                  vec4f(f32(steps),f32(trials),f32(skipped),0.0));
    }
}
