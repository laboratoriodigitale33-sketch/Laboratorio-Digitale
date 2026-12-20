// Il thread grafico richiede un solo fotogramma alla volta. Il buffer
// restituito dal browser viene riutilizzato al fotogramma successivo.
const suffix = self.location.search;
importScripts('fluid.js' + suffix);
const ready = FluidModule({ locateFile: name => name + suffix });
const N = 390 * 208;
let step = 0, epoch = -1, fields, wall, failed;

self.onmessage = async ({ data }) => {
  try {
    const m = await ready;
    const { action, version, vel, visc } = data;
    if (action === 'reset') {
      epoch = version;
      m._build_obstacle(data.scene, data.radius);
      m._set_params(vel, visc);
      m._reset_fields();
      fields = ['ux', 'uy', 'vort', 'pres', 'dye'].map(key => {
        const offset = m['_get_' + key]() / 4;
        return m.HEAPF32.subarray(offset, offset + N);
      });
      wall = m.HEAPU8.slice(m._get_wall(), m._get_wall() + N);
      step = 0;
      failed = false;
      self.postMessage({ version, wall });
    } else if (epoch !== version || failed) return;
    else if (action === 'params') m._set_params(vel, visc);
    else if (action === 'force') m._add_force(data.x, data.y, data.fx, data.fy, 10);
    else if (action === 'perturb') m._add_turbulence(0.025);
    else if (action === 'frame') {
      const start = performance.now();
      let done = 0;
      while (done < data.steps && (done === 0 || performance.now() - start < 13)) {
        if (!m._step()) {
          failed = true;
          self.postMessage({ version, error: 'Instabilità numerica. Riduci la velocità o aumenta la viscosità, poi riavvia.' });
          return;
        }
        step++;
        done++;
      }
      m._compute_vorticity();
      const buffer = data.buffer || new ArrayBuffer(5 * N * 4);
      const view = new Float32Array(buffer);
      fields.forEach((f,i) => view.set(f, i*N));
      self.postMessage({ version, buffer, step, done }, [buffer]);
    }
  } catch (error) {
    self.postMessage({ version: data.version, error: error.message });
  }
};
