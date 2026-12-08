// Test the actual browser-facing WASM API without a browser or dependencies.
import { readFile } from "node:fs/promises";
import assert from "node:assert/strict";
const { instance } = await WebAssembly.instantiate(await readFile(new URL("./dist/clothoid.wasm", import.meta.url)), {});
const e = instance.exports;
function packet(status) {
  const msg = new TextDecoder().decode(new Uint8Array(e.memory.buffer, e.error_ptr(), e.error_len()));
  assert.equal(status, 0, msg);
  const v = new Float64Array(e.memory.buffer, e.packet_ptr(), e.packet_len()).slice();
  assert.equal(v[0], 1);
  assert.equal(v.length, 12 + v[1] * 5 + v[2] * 3);
  assert.ok(v.every(Number.isFinite));
  return v;
}
function close(a, b, tol = 1e-9) { assert.ok(Math.abs(a-b) < tol, `${a} != ${b}`); }
let p = packet(e.explore(0.1, 0.2, 4, 0, 0.5, 0.3));
close(p[3], 4); close(p[4], 2); close(p[8], 0.5);
assert.equal(p[1], p[2]);
p = packet(e.hermite(0, 0, 0.1, 4, 2, 0.6, 1));
close(p[5], 4); close(p[6], 2); close(p[7], 0.6);
e.reset_waypoints();
for (const [x,y] of [[0,0],[1,0.5],[2.5,0.1],[4,1],[5,0]]) assert.equal(e.add_waypoint(x,y),0);
p = packet(e.spline(0, 0, 0, 1));
close(p[5], 5); close(p[6], 0); close(p[8], 0);
assert.equal(p[11], 4);
e.reset_waypoints();
for (const [x,y] of [[0,0],[2,0],[2,2],[0,2]]) assert.equal(e.add_waypoint(x,y),0);
p = packet(e.spline(2, 0, 0, 1));
close(p[5], 0); close(p[6], 0);
p = packet(e.projection(0,0,5,0,2,1.5));
close(p[4],2); close(p[9],1.5); close(p[10],1.5);
assert.equal(e.hermite(0,0,0,0,0,0,0.5),1);
assert.ok(e.error_len()>0);
assert.equal(e.packet_len(),0);
console.log("WASM smoke test passed: exploration, G1 fit, open/closed G2 splines, projection and recoverable errors.");
