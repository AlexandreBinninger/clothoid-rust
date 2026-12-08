import { readFileSync } from 'node:fs';
import { initSync } from './clothoid_wasm.js';
initSync({ module: readFileSync(new URL('./clothoid_wasm_bg.wasm', import.meta.url)) });
export { Bounds, Curve, Projection, Sample, fresnel } from './clothoid_wasm.js';
