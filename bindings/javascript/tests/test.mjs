import assert from 'node:assert/strict';
import { Curve, fresnel } from 'clothoid-rust';
const a = (...values) => new Float64Array(values);
const near = (actual, expected) => assert.ok(Math.abs(actual - expected) < 1e-8, `${actual} vs ${expected}`);
const line = new Curve(0, 0, 0, 0, 0, 5);
const p = line.sample(2.5);
assert.deepEqual([p.x, p.y, p.heading, p.curvature], [2.5, 0, 0, 0]); p.free();
assert.deepEqual(line.sampleMany(a(0, 2.5, 5)), a(0, 0, 0, 0, 2.5, 0, 0, 0, 5, 0, 0, 0));
assert.deepEqual(line.offsetPosition(2, 1), a(2, 1));
const q = line.project(2, 3);
assert.deepEqual([q.s, q.x, q.y, q.distance, q.lateral], [2, 2, 0, 3, 3]); q.free();
const box = line.bounds();
[box.min_x, box.min_y, box.max_x, box.max_y].forEach((actual, i) => near(actual, [0, 0, 5, 0][i])); box.free();
assert.deepEqual(line.segments(), a(0, 0, 0, 0, 0, 5));
assert.throws(() => line.sample(NaN)); line.free();
for (const c of [Curve.fitG1(a(0, 0, 0), a(5, 2, .5)), Curve.fitG2(a(0, 0, 0, 0), a(5, 2, .5, 0))]) {
    const end = c.sample(c.length);
    near(end.x, 5); near(end.y, 2); near(end.heading, .5); end.free(); c.free();
}
const points = a(0, 0, 2, 1, 4, 0, 6, 1);
const spline = Curve.spline(points);
for (const [i, s] of spline.waypointParameters().entries()) {
    const point = spline.sample(s);
    near(point.x, points[2 * i]); near(point.y, points[2 * i + 1]); point.free();
}
spline.free();
const clamped = Curve.splineClamped(points, 0, 0);
const start = clamped.sample(0); near(start.heading, 0); start.free(); clamped.free();
const loop = Curve.splinePeriodic(a(0, 0, 2, 0, 2, 2, 0, 2));
const first = loop.sample(0), last = loop.sample(loop.length);
near(first.x, last.x); near(first.y, last.y); near(first.curvature, last.curvature);
first.free(); last.free(); loop.free();
const [cos, sin] = fresnel(Math.PI, 0, 0);
near(cos, .7798934003768228); near(sin, .4382591473903548);
assert.throws(() => Curve.fitG1(a(0, 0), a(1, 2, 0)), /expected/);
assert.throws(() => Curve.spline(a(0, 0, 1)), /flattened/);
assert.throws(() => new Curve(0, 0, 0, 0, 0, -1));
console.log('Node/WebAssembly API smoke tests passed');
