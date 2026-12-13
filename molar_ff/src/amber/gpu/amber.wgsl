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
