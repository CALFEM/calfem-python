// Edit a CALFEM geometry in a notebook: move points, divide lines, remove points and set markers.
// Used by GeometryEditor in widgets.py

const SVG = "http://www.w3.org/2000/svg";
const WIDTH = 640, HEIGHT = 360, MARGIN = 45;
const BLUE = "#257de0", ORANGE = "#f07030", GRAY = "#888";

function make(name, attributes, parent, text) {
  const node = document.createElementNS(SVG, name);
  for (const key in attributes) node.setAttribute(key, attributes[key]);
  if (text !== undefined) node.textContent = text;
  parent.appendChild(node);
  return node;
}

const copy = (state) => JSON.parse(JSON.stringify(state));
const round = (x) => Number(x.toPrecision(10));

// ----- Curves -------------------------------------------------------------------------------

// Points along a curve. Splines go through all points, as in Gmsh
function curvePoints(curve, points) {
  const p = curve.points.map((id) => points[id]);
  if (curve.type === "Circle") {
    const [a, c, b] = p, r = Math.hypot(a[0] - c[0], a[1] - c[1]);
    const start = Math.atan2(a[1] - c[1], a[0] - c[0]);
    let angle = Math.atan2(b[1] - c[1], b[0] - c[0]) - start;
    if (angle > Math.PI) angle -= 2*Math.PI;
    if (angle < -Math.PI) angle += 2*Math.PI;
    const line = Array.from({length: 25}, (_, i) => [c[0] + r*Math.cos(start + angle*i/24),
                                                     c[1] + r*Math.sin(start + angle*i/24)]);
    return [a, ...line.slice(1, -1), b];          // the ends without rounding errors
  }
  if (p.length === 2) return p;
  const closed = curve.points[0] === curve.points.at(-1), n = p.length, out = [];
  const outside = (a, b) => [2*a[0] - b[0], 2*a[1] - b[1]];
  const before = closed ? p[n - 2] : outside(p[0], p[1]);
  const after = closed ? p[1] : outside(p[n - 1], p[n - 2]);
  const q = [before, ...p, after];
  for (let i = 1; i < n; i++)
    for (let k = i === 1 ? 0 : 1; k <= 12; k++) {
      const t = k/12;
      out.push([0, 1].map((j) => 0.5*(2*q[i][j] + (q[i + 1][j] - q[i - 1][j])*t
        + (2*q[i - 1][j] - 5*q[i][j] + 4*q[i + 1][j] - q[i + 2][j])*t*t
        + (3*q[i][j] - q[i - 1][j] - 3*q[i + 1][j] + q[i + 2][j])*t*t*t)));
    }
  return out;
}

const ends = (curve) => [curve.points[0], curve.points.at(-1)];
const straight = (curve) => curve.type === "Spline" && curve.points.length === 2;

// ----- Is the geometry possible? --------------------------------------------------------------

function segmentsCross(a, b, c, d) {
  const same = (p, q) => p[0] === q[0] && p[1] === q[1];
  if (same(a, c) || same(a, d) || same(b, c) || same(b, d)) return false;
  const side = (p, q, r) => Math.sign((q[0] - p[0])*(r[1] - p[1]) - (q[1] - p[1])*(r[0] - p[0]));
  return side(a, b, c)*side(a, b, d) < 0 && side(c, d, a)*side(c, d, b) < 0;
}

// Lines that bound a surface can not cross. The members of a truss can
function error(state) {
  const used = new Set(state.surfaces.flatMap((s) => [s.outer, ...s.holes].flat()));
  const lines = Object.entries(state.curves).map(([id, c]) => [Number(id), curvePoints(c, state.points)]);
  for (const [id, line] of lines)
    if (Math.max(...line.map((p) => Math.hypot(p[0] - line[0][0], p[1] - line[0][1]))) === 0)
      return "A line has no length";
  const sides = lines.filter(([id]) => used.has(id));
  for (let i = 0; i < sides.length; i++)
    for (let j = i + 1; j < sides.length; j++)
      for (let m = 1; m < sides[i][1].length; m++)
        for (let n = 1; n < sides[j][1].length; n++)
          if (segmentsCross(sides[i][1][m - 1], sides[i][1][m], sides[j][1][n - 1], sides[j][1][n]))
            return "Two lines cross";
  return "";
}

// ----- Changes ---------------------------------------------------------------------------------

function movePoint(state, id, target) {
  const points = state.points, old = points[id];
  const arcs = Object.values(state.curves).filter((c) => c.type === "Circle");
  points[id] = target;

  const about = (center) => new Set(arcs.filter((c) => c.points[1] === center).flatMap(ends));
  for (const p of about(id))                      // the center moves the whole arc
    points[p] = [points[p][0] + target[0] - old[0], points[p][1] + target[1] - old[1]];
  for (const center of new Set(arcs.filter((c) => ends(c).includes(id)).map((c) => c.points[1]))) {
    const c = points[center], r = Math.hypot(target[0] - c[0], target[1] - c[1]);
    for (const p of about(center)) if (p !== id) { // a point on the arc changes the radius
      const angle = Math.atan2(points[p][1] - c[1], points[p][0] - c[0]);
      const clean = (x) => (Math.abs(x) < 1e-9*r ? 0 : round(x));
      points[p] = [clean(c[0] + r*Math.cos(angle)), clean(c[1] + r*Math.sin(angle))];
    }
  }
}

const nextId = (items) => Math.max(-1, ...Object.keys(items).map(Number)) + 1;
const loops = (state) => state.surfaces.flatMap((s) => [s.outer, ...s.holes]);

function divideLine(state, id, at) {
  const curve = state.curves[id], [a, b] = curve.points;
  const point = nextId(state.points), added = nextId(state.curves);
  state.points[point] = at;
  state.curves[id] = {...curve, points: [a, point]};
  state.curves[added] = {...curve, points: [point, b]};
  for (const loop of loops(state)) {
    const i = loop.indexOf(Number(id));
    if (i < 0) continue;
    const before = state.curves[loop.at(i - 1)];
    // The loop can go along the line or against it
    loop.splice(i, 1, ...(ends(before).includes(a) ? [Number(id), added] : [added, Number(id)]));
  }
  return point;
}

function removablePoint(state, id) {
  const curves = Object.entries(state.curves).filter(([, c]) => c.points.includes(id));
  if (curves.length !== 2 || !curves.every(([, c]) => straight(c) && !c.fixed)) return null;
  if (loops(state).some((loop) => loop.includes(Number(curves[0][0])) && loop.length <= 3)) return null;
  return curves;
}

function removePoint(state, id) {
  const [[keep, first], [gone, second]] = removablePoint(state, id);
  const other = second.points.find((p) => p !== id);
  first.points = first.points.map((p) => (p === id ? other : p));
  delete state.curves[gone];
  delete state.points[id];
  for (const loop of loops(state))
    if (loop.includes(Number(gone))) loop.splice(loop.indexOf(Number(gone)), 1);
}

// ----- The widget ------------------------------------------------------------------------------

function render({model, el}) {
  let state = copy(model.get("_state")), selected = null, undo = [], drag = null;
  const first = copy(state), move = model.get("_move"), step = model.get("_grid");

  const xy = Object.values(state.points);
  const low = [0, 1].map((i) => Math.min(...xy.map((p) => p[i])));
  const high = [0, 1].map((i) => Math.max(...xy.map((p) => p[i])));
  const scale = Math.min((WIDTH - 2*MARGIN)/(high[0] - low[0] || 1e-9),
                         (HEIGHT - 2*MARGIN)/(high[1] - low[1] || 1e-9));
  const origin = [0, 1].map((i) => (low[i] + high[i])/2);
  const screen = (p) => [WIDTH/2 + (p[0] - origin[0])*scale, HEIGHT/2 - (p[1] - origin[1])*scale];
  const world = (event) => {
    const p = new DOMPoint(event.clientX, event.clientY).matrixTransform(svg.getScreenCTM().inverse());
    const inside = (x, size) => Math.min(Math.max(x, 8), size - 8);
    return [origin[0] + (inside(p.x, WIDTH) - WIDTH/2)/scale, origin[1] - (inside(p.y, HEIGHT) - HEIGHT/2)/scale];
  };
  const snap = (p, event) => (event.altKey ? p : p.map((x) => Math.round(x/step)*step)).map(round);
  const directions = (id) => (move === null ? "xy" : move[id] || "");

  const box = document.createElement("div");
  box.className = "calfem-geometry-editor";
  box.style.cssText = `max-width:${WIDTH}px;font:13px sans-serif;color:#222;background:white;`
    + "border:1px solid #ccc;border-radius:4px;user-select:none";
  const svg = make("svg", {viewBox: `0 0 ${WIDTH} ${HEIGHT}`}, box);
  svg.style.cssText = "display:block;width:100%;touch-action:none";
  const bar = document.createElement("div");
  bar.style.cssText = "display:flex;gap:8px;align-items:center;padding:5px 8px;min-height:26px;border-top:1px solid #ddd";
  box.appendChild(bar);
  el.appendChild(box);

  function change(edit) {
    const before = copy(state);
    edit();
    undo.push(before);
    finish();
  }

  function finish() {
    if (!error(state)) send();
    draw();
  }

  function send() {
    model.set("_state", copy(state));
    model.save_changes();
  }

  function draw() {
    svg.replaceChildren();
    const message = error(state);
    for (let i = Math.ceil((origin[0] - WIDTH/2/scale)/step); screen([i*step, 0])[0] < WIDTH; i++)
      make("path", {d: `M${screen([i*step, 0])[0]} 0V${HEIGHT}`, stroke: "#eee"}, svg);
    for (let i = Math.ceil((origin[1] - HEIGHT/2/scale)/step); screen([0, i*step])[1] > 0; i++)
      make("path", {d: `M0 ${screen([0, i*step])[1]}H${WIDTH}`, stroke: "#eee"}, svg);

    for (const surface of state.surfaces) {
      const d = [surface.outer, ...surface.holes].map((loop) => {
        let path = [];
        loop.forEach((id, i) => {
          let line = curvePoints(state.curves[id], state.points);
          const next = ends(state.curves[loop[(i + 1) % loop.length]]);
          if (loop.length > 1 && !next.includes(ends(state.curves[id])[1])) line = line.reverse();
          path = path.concat(line);
        });
        return "M" + path.map((p) => screen(p).join(" ")).join("L") + "Z";
      }).join("");
      make("path", {d, fill: "#dbe9fa", "fill-rule": "evenodd"}, svg);
    }

    for (const [id, curve] of Object.entries(state.curves)) {
      const line = curvePoints(curve, state.points).map(screen);
      const d = "M" + line.map((p) => p.join(" ")).join("L");
      const chosen = selected && selected.curve === id;
      make("path", {d, fill: "none", stroke: message ? "#d03030" : chosen ? ORANGE : "#333",
                    "stroke-width": chosen ? 3 : 1.7}, svg);
      const hit = make("path", {d, fill: "none", stroke: "transparent", "stroke-width": 14,
                                "data-curve": id}, svg);
      hit.style.cursor = "pointer";
      hit.onclick = () => { selected = {curve: id}; draw(); };
      if (straight(curve) && !curve.fixed && move === null)
        hit.ondblclick = (event) => change(() => {
          selected = {point: divideLine(state, id, snap(world(event), event))};
        });
      if (curve.marker) {
        const m = line.length === 2 ? [(line[0][0] + line[1][0])/2, (line[0][1] + line[1][1])/2]
                                    : line[Math.floor(line.length/2)];
        const w = 8*String(curve.marker).length + 8;
        make("rect", {x: m[0] - w/2, y: m[1] - 9, width: w, height: 18, rx: 4, fill: "white",
                      stroke: ORANGE, "pointer-events": "none"}, svg);
        make("text", {x: m[0], y: m[1] + 4.5, "text-anchor": "middle", "font-size": 13,
                      "pointer-events": "none"}, svg, curve.marker);
      }
    }

    for (const id of Object.keys(state.points).map(Number)) {
      const [x, y] = screen(state.points[id]), free = directions(id);
      const chosen = selected && selected.point === id;
      const dot = make("circle", {cx: x, cy: y, r: free ? 6 : 3.5, stroke: "white", "stroke-width": 1.5,
                                  fill: chosen ? ORANGE : free ? BLUE : GRAY, "data-point": id}, svg);
      if (free) dot.style.cursor = {x: "ew-resize", y: "ns-resize", xy: "move"}[free];
      dot.onpointerdown = (event) => {
        selected = {point: id};
        if (free) { drag = {id, before: copy(state), moved: false}; svg.setPointerCapture(event.pointerId); }
        draw();
      };
    }
    drawBar(message);
  }

  svg.onpointermove = (event) => {
    if (!drag) return;
    const free = directions(drag.id), old = state.points[drag.id], p = snap(world(event), event);
    const target = [free.includes("x") ? p[0] : old[0], free.includes("y") ? p[1] : old[1]];
    if (target[0] === old[0] && target[1] === old[1]) return;
    movePoint(state, drag.id, target);
    drag.moved = true;
    if (model.get("continuous_update") && !error(state)) send();
    draw();
  };
  svg.onpointerup = svg.onpointercancel = () => {
    if (!drag) return;
    const {moved, before} = drag;
    drag = null;
    if (moved) { undo.push(before); finish(); }
  };

  function drawBar(message) {
    bar.replaceChildren();
    const add = (tag, properties) => {
      const node = Object.assign(document.createElement(tag), properties);
      bar.appendChild(node);
      return node;
    };
    const field = (label, value, disabled, set) => {
      add("span", {textContent: label});
      const input = add("input", {value, disabled});
      input.style.cssText = "width:70px;color:#222;background:white";
      input.onchange = () => { if (input.value.trim() !== "" && isFinite(input.value)) set(Number(input.value)); else draw(); };
      input.onkeydown = (event) => event.stopPropagation();
    };

    if (message) add("b", {textContent: message + ". The result is not updated"}).style.color = "#d03030";
    else if (selected && selected.point !== undefined && state.points[selected.point]) {
      const id = selected.point, p = state.points[id], free = directions(id);
      add("b", {textContent: "Point " + id});
      field("x", p[0], !free.includes("x"), (x) => change(() => movePoint(state, id, [x, p[1]])));
      field("y", p[1], !free.includes("y"), (y) => change(() => movePoint(state, id, [p[0], y])));
      if (move === null && removablePoint(state, id))
        add("button", {textContent: "Remove point",
                       onclick: () => change(() => { removePoint(state, id); selected = null; })});
    } else if (selected && state.curves[selected.curve]) {
      const curve = state.curves[selected.curve];
      add("b", {textContent: "Line " + selected.curve});
      field("marker", curve.marker, false, (m) => change(() => { curve.marker = Math.round(m); }));
    } else add("span", {textContent: "Drag a blue point" + (move === null ? ". Double-click a line to add a point" : "")});

    const space = add("span", {});
    space.style.flex = 1;
    add("button", {textContent: "Undo", disabled: !undo.length,
                   onclick: () => { state = undo.pop(); selected = null; finish(); }});
    add("button", {textContent: "Reset", disabled: !undo.length,
                   onclick: () => change(() => { state = copy(first); selected = null; })});
  }

  // The same editor can be shown in several places
  model.on("change:_state", () => {
    const changed = model.get("_state");
    if (drag || JSON.stringify(changed) === JSON.stringify(state)) return;
    state = copy(changed);
    selected = null;
    draw();
  });

  draw();
}

export default {render};
