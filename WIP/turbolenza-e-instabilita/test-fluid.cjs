// node test-fluid.cjs [--long]   (dopo la compilazione WebAssembly)
const assert = require('node:assert/strict');
const FluidModule = require('./fluid.js');
const nx = 390, ny = 208, n = nx*ny;
const full = process.argv.includes('--long');
const cases = [
  [0, .08, .008], [1, .07, .009], [2, .018, .009],
  [3, .065, .009], [4, .055, .014], [5, .08, .006],
];

FluidModule().then(m => {
  function field(key) {
    const start = m['_get_'+key]()/4;
    return m.HEAPF32.subarray(start, start+n);
  }
  const [u,v,p,w,d] = ['ux','uy','pres','vort','dye'].map(field);
  const solid = m.HEAPU8.subarray(m._get_wall(),m._get_wall()+n);

  for (const [id, speed, viscosity] of cases) {
    m._build_obstacle(id, id===2 ? 58 : 16);
    m._set_params(speed, viscosity);
    m._reset_fields();
    m._compute_vorticity();
    if (id===5) assert.ok(w[104*nx+32] < 0, 'segno del taglio KH');
    if (id===2) assert.equal(solid.reduce((s,x)=>s+x,0), 5*(ny-58));

    const count = full ? (id===2 ? 22000 : 12000) : 180;
    let inlet=0, slit=0, outlet=0;
    for (let t=1;t<=count;t++) {
      if (t===(full ? 4001 : 61)) {
        m._add_turbulence(.025);
        m._add_force(145,102,.02,.04,10);
      }
      assert.equal(m._step(),1,'instabilità nello scenario '+id+' al passo '+t);
      if (t===61 && !full) assert.ok(v[102*nx+145]>.01, 'impulso perso');
      if (full && t>count/2 && t%20===0 && id!==5) {
        for (let k=0;k<n;k+=nx) {
          inlet += u[k]*(1+3*p[k]);
          slit += u[k+109]*(1+3*p[k+109]);
          outlet += u[k+nx-1]*(1+3*p[k+nx-1]);
        }
      }
    }
    m._compute_vorticity();
    let minDye=1, maxDye=0;
    for (let k=0;k<n;k++) {
      assert.ok(Number.isFinite(u[k]+v[k]+p[k]+w[k]));
      assert.ok(d[k]>=-1e-5 && d[k]<=1.00001);
      if (solid[k]) assert.ok(u[k]===0 && v[k]===0 && d[k]===0);
      else {
        minDye=Math.min(minDye,d[k]);
        maxDye=Math.max(maxDye,d[k]);
      }
    }
    assert.ok(maxDye-minDye>.5);
    if (full && id!==5) {
      assert.ok(inlet>0 && Math.abs(outlet/inlet-1)<.05, 'portata ingresso/uscita');
      if (id===2) assert.ok(Math.abs(slit/inlet-1)<.03, 'portata della fessura');
    }
    console.log('OK scenario',id,'passi',count);
  }
}).catch(error => {
  console.error(error);
  process.exitCode = 1;
});
