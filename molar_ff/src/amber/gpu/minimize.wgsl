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

__EVALUATE__

fn evaluate(i: u32, pos: vec3f) -> vec4f {
    xyz[i] = pos;
    workgroupBarrier();
    if i >= opt.n { return vec4f(0.0); }
    var value = bonded(i);
    for (var j=0u; j<opt.n; j++) {
        let p = pairs[j*opt.n+i];
        if p.w != 0.0 { value += pair_value(pos-xyz[j],p); }
    }
    if !valid(value.w) || !valid(dot(value.xyz,value.xyz)) {
        return vec4f(0.0,0.0,0.0,1e35);
    }
    return vec4f(select(vec3f(0.0),value.xyz,atoms[i].movable!=0u),value.w);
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
