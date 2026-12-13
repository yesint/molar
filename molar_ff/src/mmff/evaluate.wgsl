// Halgren, MMFF.I (1996), EB, EA, EBA, ET, EOOP, EvdW and EQ.
// Same coefficients, derivatives and units as mmff/energy.rs.
// Each lane accumulates its own gradient and a fraction of each energy.
fn evaluate(i: u32, pos: vec3f) -> vec4f {
    xyz[i] = pos;
    workgroupBarrier();
    if i >= opt.n { return vec4f(0.0); }
    let atom = atoms[i];
    var g = vec3f(0.0);
    var e = 0.0;
    let invalid = vec4f(0.0,0.0,0.0,1e35);
    for (var t = atom.begin; t < atom.end; t++) {
        let term = terms[t];
        let id = term.ids;
        let p = term.p;
        let u = xyz[id.x] - xyz[id.y];
        let uu = dot(u,u);
        if uu < 1e-24 { return invalid; }
        if p.w == 2.0 {
            let r = sqrt(uu);
            let d = r-p.y;
            let c = -20.0*d;
            e += 0.25*p.x*d*d*(1.0+c+(7.0/12.0)*c*c);
            g += select(-1.0,1.0,i==id.x)*p.x*d*(1.0+1.5*c+(7.0/6.0)*c*c)*u/r;
            continue;
        }
        let v = xyz[id.z] - xyz[id.y];
        let vv = dot(v,v);
        if vv < 1e-24 { return invalid; }
        if p.w == 3.0 || p.w == 5.0 {
            let inv = inverseSqrt(uu*vv);
            let co = clamp(dot(u,v)*inv,-1.0,1.0);
            let sn = length(cross(u,v))*inv;
            var dc = p.x;
            var dr = 0.0;
            if p.w == 3.0 && p.z == 1.0 {
                e += p.x*(1.0+co)/3.0;
            } else {
                if sn < 1e-12 { return invalid; }
                let theta = atan2(sn,co);
                if p.w == 5.0 {
                    let h = p.x*(sqrt(uu)-p.y);
                    e += h*(theta-p.z)/3.0;
                    dc = -h/sn;
                    dr = p.x*(theta-p.z);
                } else {
                    let d = theta-p.y;
                    let c = -0.006981317*degrees(d);
                    e += p.x*d*d*(1.0+c)/6.0;
                    dc = -p.x*d*(1.0+1.5*c)/sn;
                }
            }
            let a = dc*(v*inv-u*(co/uu))+u*(dr/sqrt(uu));
            let b = dc*(u*inv-v*(co/vv));
            g += select(select(-a-b,b,i==id.z),a,i==id.x);
        } else if p.w == 4.0 {
            let w = xyz[id.w]-xyz[id.z];
            let m = cross(-u,v);
            let n = cross(v,w);
            let mm = dot(m,m);
            let nn = dot(n,n);
            if min(mm,nn) < 1e-28 { return invalid; }
            let inv = inverseSqrt(mm*nn);
            let co = clamp(dot(m,n)*inv,-1.0,1.0);
            e += 0.25*(p.x*(1.0+co)+2.0*p.y*(1.0-co*co)+p.z*(1.0+co*(4.0*co*co-3.0)));
            let scale = vv*dot(u,n)*inv*(p.x-4.0*p.y*co+p.z*(12.0*co*co-3.0));
            let a = m*(-scale/mm);
            let d = n*(scale/nn);
            let h = (-a*dot(u,v)-d*dot(w,v))/vv;
            g += select(select(select(h-d,d,i==id.w),-a-h,i==id.y),a,i==id.x);
        } else {
            let w = xyz[id.w]-xyz[id.y];
            let n = cross(u,v);
            let ww = dot(w,w);
            let nn = dot(n,n);
            if ww < 1e-24 || nn < 1e-28 { return invalid; }
            let inv = inverseSqrt(nn*ww);
            let sn = clamp(dot(n,w)*inv,-1.0,1.0);
            let co = sqrt(max(1.0-sn*sn,1e-14));
            let chi = atan2(sn,co);
            let scale = p.x*chi/co;
            e += 0.125*p.x*chi*chi;
            let dn = scale*(w*inv-n*(sn/nn));
            let d = scale*(n*inv-w*(sn/ww));
            let a = cross(v,dn);
            let c = cross(dn,u);
            g += select(select(select(-a-c-d,c,i==id.z),d,i==id.w),a,i==id.x);
        }
    }
    for (var j=0u; j<opt.n; j++) {
        let p = pairs[j*opt.n+i];
        if p.w == 0.0 { continue; }
        let delta = pos-xyz[j];
        let r = length(delta);
        if r < 1e-12 { return invalid; }
        let t = r/p.x;
        let t3 = t*t*t;
        let t6 = t3*t3;
        let den = 1.0/(t+0.07);
        let y = 1.07*den;
        let y3 = y*y*y;
        let h = p.y*y3*y3*y;
        let b = 1.0/(t6*t+0.12);
        let lj = h*(1.12*b-2.0);
        let inv = 1.0/(r+0.005);
        let el = p.z*inv;
        e += 0.5*(lj+el);
        g -= delta*((7.0*(lj*den+1.12*h*b*b*t6)/p.x+el*inv)/r);
    }
    if !valid(e) || !valid(dot(g,g)) { return invalid; }
    return vec4f(select(vec3f(0.0),g,atom.movable!=0u),e);
}
