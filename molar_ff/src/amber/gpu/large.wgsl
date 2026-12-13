// One global invocation per atom. Each row accumulates one gradient and
// a share of the energy, so adjacent workgroups never update the same atom.
struct Options { n: u32, stride: u32, cutoff: f32, switch_at: f32 }
struct Atom { begin: u32, end: u32, diagonal: f32, movable: u32 }
struct Term { ids: vec4u, p: vec4f }
@group(0) @binding(0) var<uniform> opt: Options;
@group(0) @binding(1) var<storage, read> atoms: array<Atom>;
@group(0) @binding(2) var<storage, read> terms: array<Term>;
@group(0) @binding(3) var<storage, read> rows: array<vec4u>;
@group(0) @binding(4) var<storage, read> params: array<vec4f>;
@group(0) @binding(5) var<storage, read> xyz: array<vec3f>;
@group(0) @binding(6) var<storage, read> cells: array<u32>;
@group(0) @binding(7) var<storage, read_write> output: array<vec4f>;

__EVALUATE__

@compute @workgroup_size(128)
fn minimize(@builtin(global_invocation_id) id: vec3u) {
    let i = id.x + id.y*opt.stride;
    if i >= opt.n { return; }
    var value = bonded(i);
    let pos = xyz[i];
    let row = rows[i];
    // MMFF supplies all active pairs. Amber supplies only graph exceptions,
    // including the untruncated 1-4 terms, even outside the spatial bins.
    for (var k=row.x; k<row.y; k++) {
        let rec = rows[k];
        let j = rec.x;
        let p = bitcast<vec3f>(rec.yzw);
        if (atoms[i].movable | atoms[j].movable) != 0u && (p.y != 0.0 || p.z != 0.0) {
            value += pair_value(pos-xyz[j],vec4f(p,-1.0));
        }
    }
    if opt.cutoff > 0.0 {
        let a = params[i];
        let start = cells[i];
        let end = cells[start];
        for (var k=start+1u; k<end; k++) {
            let j = cells[k];
            if j == i { continue; }
            let delta = pos-xyz[j];
            if dot(delta,delta) >= opt.cutoff*opt.cutoff { continue; }
            if (atoms[i].movable | atoms[j].movable) == 0u { continue; }
            // Most neighbours are outside the index span of the exceptions.
            if j >= row.z && j <= row.w {
                var excluded = false;
                for (var e=row.x; e<row.y; e++) {
                    if rows[e].x == j { excluded = true; break; }
                }
                if excluded { continue; }
            }
            let b = params[j];
            let p = vec4f(a.x+b.x,a.y*b.y,__COULOMB__*a.z*b.z,1.0);
            if p.y != 0.0 || p.z != 0.0 { value += pair_value(delta,p); }
        }
    }
    output[i] = vec4f(select(vec3f(0.0),value.xyz,atoms[i].movable!=0u),value.w);
}
