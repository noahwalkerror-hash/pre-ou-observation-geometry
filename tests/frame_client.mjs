// Exercise the component between Python reruns using the two slider DOM APIs.
import assert from "node:assert/strict";
import {readFile} from "node:fs/promises";

const asset = name => new URL("../pre_ou/observation_frame." + name, import.meta.url);
const script = await readFile(asset("js"), "utf8");
const {default: render} = await import("data:text/javascript," + encodeURIComponent(script));
const markup = await readFile(asset("svg"), "utf8");
const parts = new Map();
for (const [, name] of markup.matchAll(/data-frame="([^"]+)"/g)) {
  parts.set(name, {setAttribute(key, value) { this[key] = String(value); }});
}
const svg = {
  dataset: {},
  querySelector(selector) { return parts.get(selector.match(/"([^"]+)"/)[1]); },
};
const parentElement = {querySelector: selector => selector === "svg" ? svg : null};
const attributes = new Map();
const thumb = {value: "0", getAttribute: name => attributes.get(name)};
const control = new EventTarget();
control.querySelector = () => thumb;
globalThis.document = {querySelector: () => control};
let observedChange;
globalThis.MutationObserver = class {
  constructor(callback) { this.callback = callback; }
  observe(target, options) {
    assert.equal(target, control);
    assert.ok(options.subtree && options.attributes);
    observedChange = attribute => {
      if (options.attributeFilter.includes(attribute)) this.callback();
    };
  }
  disconnect() { observedChange = undefined; }
};

const critical = Math.asin(Math.sqrt(2) - 1) * 180 / Math.PI;
const cleanup = render({parentElement, data: {angle: critical, eliminate: "h"}});
const axes = parts.get("axes");
const guide = parts.get("projection-guide");
const projectedLength = parts.get("projected-length");
const foot = parts.get("projection-foot");
const readout = parts.get("direct-readout");
function verifyProjection(c, s) {
  const x = +foot.cx, y = +foot.cy;
  assert.deepEqual([+guide.x2, +guide.y2], [x, y]);
  assert.deepEqual([+projectedLength.x2, +projectedLength.y2], [x, y]);
  // Tangent to the retained axis: (c, -s). The foot lies on this axis
  // and the segment from the foot to the red tip (0, -80) is perpendicular.
  assert.ok(Math.abs(x*s + y*c) < 1e-10);
  assert.ok(Math.abs(-x*c + (80+y)*s) < 1e-10);
  assert.deepEqual(Object.keys(parts.get("bath-direction")), ["setAttribute"]);
}
assert.equal(svg.dataset.retained, "q");
assert.equal(axes.transform, `rotate(${-critical})`);
verifyProjection(Math.cos(critical*Math.PI/180), Math.sin(critical*Math.PI/180));
attributes.set("aria-valuetext", critical.toFixed(6) + "°");
observedChange("aria-valuetext");
assert.equal(Number(svg.dataset.angle), critical);

// An ARIA thumb changes while the drag is still in progress.
attributes.clear();
attributes.set("aria-valuenow", "72.34");
observedChange("aria-valuenow");
assert.equal(axes.transform, "rotate(-72.34)");
assert.equal(Number(svg.dataset.angle), 72.34);
verifyProjection(Math.cos(72.34*Math.PI/180), Math.sin(72.34*Math.PI/180));
// A native range input also reports uncommitted changes.
attributes.clear();
thumb.value = "0";
control.dispatchEvent(new Event("input"));
assert.equal(axes.transform, "rotate(0)");
assert.equal(parts.get("arc").d, "");
verifyProjection(1, 0);
assert.deepEqual([foot.cx, foot.cy], ["0", "0"]);
assert.match(readout.textContent, /sin θ = 0$/);
thumb.value = "90";
control.dispatchEvent(new Event("input"));
assert.equal(axes.transform, "rotate(-90)");
assert.ok(Number(parts.get("q-label").y) < 0 && Number(parts.get("h-label").x) < 0);
verifyProjection(0, 1);
assert.deepEqual([foot.cx, foot.cy], ["0", "-80"]);
assert.match(readout.textContent, /sin θ = 1$/);

cleanup();
assert.equal(observedChange, undefined);
thumb.value = "10";
control.dispatchEvent(new Event("input"));
assert.equal(axes.transform, "rotate(-90)");

const cleanupX = render({parentElement, data: {angle: critical, eliminate: "y"}});
assert.equal(svg.dataset.retained, "x");
assert.equal(parts.get("retained-x").visibility, "visible");
for (const degrees of [0, 35, 90]) {
  thumb.value = String(degrees);
  control.dispatchEvent(new Event("input"));
  assert.equal(axes.transform, `rotate(${-degrees})`);
  verifyProjection(1, 0);
  assert.deepEqual([foot.cx, foot.cy], ["0", "0"]);
  assert.match(readout.textContent, /on x = 0$/);
}
cleanupX();
