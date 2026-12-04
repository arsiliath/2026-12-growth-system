/*
MIT License
Copyright (c) 2026 Arsiliath
Ten Minute Physics portions copyright 2021, 2024 Matthias Müller.

Permission is hereby granted, free of charge, to any person obtaining a copy of
this software and associated documentation files (the "Software"), to deal in
the Software without restriction, including without limitation the rights to
use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of
the Software, and to permit persons to whom the Software is furnished to do so,
subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS
FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR
COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER
IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN
CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
*/

// Written by OpenAI’s GPT-6.2 Astra, based in part on Arsiliath’s earlier simulation code.

// const w = createSystem('grow-hair', {'cell count': 200});
// step(w);  // Advance 1/60 second. Positions are in w.cells and bonds are in w.joints.

class Cell {
    constructor(x, y, radius, mass = radius * radius) {
        this.x = x;
        this.y = y;
        this.angle = 0;
        this.vx = 0;
        this.vy = 0;
        this.spin = 0;
        this.radius = radius;
        this.invMass = 1 / mass;
        this.invInertia = 2 * this.invMass / (radius * radius);
    }

    worldPoint([x, y]) {
        const c = Math.cos(this.angle);
        const s = Math.sin(this.angle);
        return [this.x + c * x - s * y, this.y + s * x + c * y];
    }
}

// One XPBD projection per substep, starting with zero accumulated multiplier.
// Macklin et al., XPBD: https://doi.org/10.1145/2994258.2994272
// Small Steps: https://doi.org/10.1145/3309486.3340247
// Off-centre dock corrections use the 2D form of Müller et al. (2020), §3.3.1.
// https://doi.org/10.1111/cgf.14105
// Müller, Ten Minute Physics, 25-joints.html:
// https://matthias-research.github.io/pages/tenMinutePhysics/25-joints.html
function solveDistance({a, b, anchorA, anchorB, length, compliance = 0, alignment}, h) {
    const [ax, ay] = a.worldPoint(anchorA);
    const [bx, by] = b.worldPoint(anchorB);
    const dx = bx - ax, dy = by - ay;
    const rx = ax - a.x, ry = ay - a.y, sx = bx - b.x, sy = by - b.y;
    const mass = a.invMass + b.invMass;
    const ia = a.invInertia, ib = b.invInertia;
    const alpha = compliance / (h * h);
    if (mass + ia + ib === 0) {
        return;
    }

    let ix, iy;
    if (length === 0) {
        // A pin joint constrains both coordinates, even when its tips coincide.
        const xx = mass + alpha + ia * ry * ry + ib * sy * sy;
        const yy = mass + alpha + ia * rx * rx + ib * sx * sx;
        const xy = -ia * rx * ry - ib * sx * sy;
        const det = xx * yy - xy * xy;
        if (det === 0) {
            return;
        }
        ix = (yy * dx - xy * dy) / det;
        iy = (xx * dy - xy * dx) / det;
    } else {
        let distance = Math.hypot(dx, dy);
        let nx, ny;
        const crossed = alignment && dx * (b.x - a.x) + dy * (b.y - a.y) < 0;
        if (distance < 1e-9 || crossed) {
            const bearing = Math.atan2(b.y - a.y, b.x - a.x);
            nx = Math.cos(bearing);
            ny = Math.sin(bearing);
            distance = dx * nx + dy * ny;
        } else {
            nx = dx / distance;
            ny = dy / distance;
        }
        const armA = rx * ny - ry * nx, armB = sx * ny - sy * nx;
        const weight = mass + ia * armA * armA + ib * armB * armB;
        if (weight === 0) {
            return;
        }
        const correction = (distance - length) / (weight + alpha);
        ix = correction * nx;
        iy = correction * ny;
    }
    apply(a, ix, iy, rx, ry);
    apply(b, -ix, -iy, sx, sy);

    function apply(cell, x, y, armX, armY) {
        const dx = x * cell.invMass, dy = y * cell.invMass;
        const turn = (armX * y - armY * x) * cell.invInertia;
        cell.x += dx;
        cell.y += dy;
        cell.angle += turn;
        cell.vx += dx / h;
        cell.vy += dy / h;
        cell.spin += turn / h;
    }
}

// Radial docks face along the line of centres. Project angle - bearing on both
// bodies using the XPBD small-step update (Macklin et al., cited above).
function solveFacing(a, b, localAngle, response, h) {
    const dx = b.x - a.x, dy = b.y - a.y;
    const d2 = dx * dx + dy * dy;
    if (d2 < 1e-12) {
        return;
    }
    const weight = a.invInertia + (a.invMass + b.invMass) / d2;
    if (weight === 0) {
        return;
    }
    const angle = a.angle + localAngle - Math.atan2(dy, dx);
    const error = Math.atan2(Math.sin(angle), Math.cos(angle));
    const bearingRate = (dx * (b.vy - a.vy) - dy * (b.vx - a.vx)) / d2;
    const rate = a.spin - bearingRate;
    // Critically damp only the relative angular motion of the dock and bond.
    const damping = 2 / response;
    const softness = 1 / (response * h) ** 2;
    const lambda = -(error + damping * rate) / (weight * (1 + damping / h + softness));
    const x = -dy * lambda / d2, y = dx * lambda / d2;
    const turn = a.invInertia * lambda;
    a.x += a.invMass * x;
    a.y += a.invMass * y;
    b.x -= b.invMass * x;
    b.y -= b.invMass * y;
    a.angle += turn;
    a.vx += a.invMass * x / h;
    a.vy += a.invMass * y / h;
    b.vx -= b.invMass * x / h;
    b.vy -= b.invMass * y / h;
    a.spin += turn / h;
}

// Normal restitution follows Müller's billiards example, expressed as an impulse
// between approaching discs.
// https://matthias-research.github.io/pages/tenMinutePhysics/03-billiard.html
function collide(a, b, bounce, alpha = 0, separationScale = 1, neighbours) {
    const dx = b.x - a.x;
    const dy = b.y - a.y;
    const radius = a.radius + b.radius;
    const d2 = dx * dx + dy * dy;
    const weight = a.invMass + b.invMass;
    let separation = radius * separationScale;
    if (d2 > separation * separation || weight === 0) {
        return;
    }
    if (separationScale > 1 && (neighbours?.has(b) ??
        a.docks?.some(dock => dock.joint?.a === b || dock.joint?.b === b))) {
        separation = radius;
        if (d2 > radius * radius) {
            return;
        }
    }
    const d = Math.sqrt(d2);
    const nx = d ? dx / d : 1;
    const ny = d ? dy / d : 0;
    const depth = (separation - d) / (weight + alpha);
    a.x -= nx * depth * a.invMass;
    a.y -= ny * depth * a.invMass;
    b.x += nx * depth * b.invMass;
    b.y += ny * depth * b.invMass;

    const speed = (b.vx - a.vx) * nx + (b.vy - a.vy) * ny;
    const impulse = -(1 + bounce) * Math.min(0, speed) / (weight + alpha);
    a.vx -= nx * impulse * a.invMass;
    a.vy -= ny * impulse * a.invMass;
    b.vx += nx * impulse * b.invMass;
    b.vy += ny * impulse * b.invMass;
}

// Rebuild once per position update. Each bin is a linked list of cell indices.
class CellGrid {
    build(world, size) {
        this.size = size;
        this.cols = Math.max(1, Math.ceil(world.width / size));
        this.rows = Math.max(1, Math.ceil(world.height / size));
        const bins = this.cols * this.rows;
        if (!this.head || this.head.length < bins) {
            this.head = new Int32Array(bins);
        }
        if (!this.next || this.next.length < world.cells.length) {
            this.next = new Int32Array(world.cells.length);
        }
        this.head.fill(-1, 0, bins);
        for (let i = world.cells.length - 1; i >= 0; i--) {
            const c = world.cells[i];
            const x = Math.max(0, Math.min(this.cols - 1, Math.floor(c.x / size)));
            const y = Math.max(0, Math.min(this.rows - 1, Math.floor(c.y / size)));
            const bin = y * this.cols + x;
            this.next[i] = this.head[bin];
            this.head[bin] = i;
        }
    }

    visit(c, range, visit) {
        const left = Math.max(0, Math.floor((c.x - range) / this.size));
        const right = Math.min(this.cols - 1, Math.floor((c.x + range) / this.size));
        const top = Math.max(0, Math.floor((c.y - range) / this.size));
        const bottom = Math.min(this.rows - 1, Math.floor((c.y + range) / this.size));
        for (let y = top; y <= bottom; y++) {
            for (let x = left; x <= right; x++) {
                for (let i = this.head[y * this.cols + x]; i !== -1; i = this.next[i]) {
                    visit(i);
                }
            }
        }
    }
}

class World {
    constructor(width, height) {
        this.width = width;
        this.height = height;
        this.cells = [];
        this.joints = [];
        this.gravity = 0;
        this.bounce = 0.8;
        this.substeps = 4;
        this.compliance = 0;
        this.contacts = true;
        this.unconnectedGapScale = 0;
        this.minGapHops = 2;
        this.dockNeighbours = new Map();
        this.grid = new CellGrid();
    }

    // Porting note for LLMs: minimum gap hops is optional. For GPU ports,
    // check only direct dock connections and skip this multi-hop search and its cache.
    neighboursWithinHops(start) {
        const cached = this.dockNeighbours.get(start);
        if (cached) {
            return cached;
        }
        const reached = new Set([start]);
        const queue = [start];
        let head = 0;
        for (let hop = 1; hop < this.minGapHops && head < queue.length; hop++) {
            const end = queue.length;
            for (; head < end; head++) {
                const c = queue[head];
                for (const dock of c.docks) {
                    const j = dock.joint;
                    if (!j) {
                        continue;
                    }
                    const next = j.a === c ? j.b : j.a;
                    if (!reached.has(next)) {
                        reached.add(next);
                        queue.push(next);
                    }
                }
            }
        }
        this.dockNeighbours.set(start, reached);
        return reached;
    }

    step(dt, substeps = this.substeps) {
        if (dt === 0) {
            return;
        }
        const h = dt / substeps;
        const alpha = this.compliance / (h * h);
        let largest = 0;
        for (const c of this.cells) {
            largest = Math.max(largest, c.radius);
        }
        for (let k = 0; k < substeps; k++) {
            for (const c of this.cells) {
                if (c.invMass === 0) {
                    continue;
                }
                c.vy += this.gravity * h;
                c.x += c.vx * h;
                c.y += c.vy * h;
                c.angle += c.spin * h;
            }
            for (const joint of this.joints) {
                const s = joint.alignment;
                if (s) {
                    // Set the angular response rate in radians/s, independent of cell size.
                    solveFacing(joint.a, joint.b, joint.da.angle, 48 * s, h);
                    solveFacing(joint.b, joint.a, joint.db.angle, 48 * s, h);
                }
                solveDistance(joint, h);
            }
            if (this.contacts && this.cells.length > 1) {
                // Extra surface clearance is measured in multiples of the pair's mean radius.
                const scale = 1 + this.unconnectedGapScale / 2;
                this.grid.build(this, Math.max(4, 2 * largest * scale));
                this.cells.forEach((c, i) => {
                    const nearby = scale > 1 && this.minGapHops > 2 && c.docks
                        ? this.neighboursWithinHops(c) : null;
                    this.grid.visit(c, (c.radius + largest) * scale, j => {
                        if (j > i) {
                            collide(c, this.cells[j], this.bounce, alpha, scale, nearby);
                        }
                    });
                });
            }
            for (const c of this.cells) {
                if (c.invMass === 0) {
                    continue;
                }
                if (c.x < c.radius) {
                    c.x = c.radius;
                    c.vx = Math.max(c.vx, -c.vx * this.bounce);
                } else if (c.x > this.width - c.radius) {
                    c.x = this.width - c.radius;
                    c.vx = Math.min(c.vx, -c.vx * this.bounce);
                }
                if (c.y < c.radius) {
                    c.y = c.radius;
                    c.vy = Math.max(c.vy, -c.vy * this.bounce);
                } else if (c.y > this.height - c.radius) {
                    c.y = this.height - c.radius;
                    c.vy = Math.min(c.vy, -c.vy * this.bounce);
                }
            }
        }
    }
}

const dt = 1 / 60;

const sizes = [128, 256, 512, 1024];

function random(w) {
    w.seed = (Math.imul(w.seed, 1664525) + 1013904223) >>> 0;
    return w.seed / 4294967296;
}

function populate(w) {
    const limit = w.params['cell count'];
    const count = w.grows ? Math.min(limit, Math.max(30, w.cells.length)) : limit;
    const radius = w.params['cell size'];
    w.cells.length = Math.min(w.cells.length, count);
    for (const c of w.cells) {
        if (c.partners) {
            c.partners = c.partners.filter(j => j < count);
        }
        c.radius = radius;
        c.invMass = 1 / (radius * radius);
        c.invInertia = 2 * c.invMass * c.invMass;
    }
    while (w.cells.length < count) {
        const x = radius + random(w) * (w.width - 2 * radius);
        const y = radius + random(w) * (w.height - 2 * radius);
        const c = new Cell(x, y, radius);
        if (w.centerFirstCell && w.cells.length === 0) {
            c.x = w.width / 2;
            c.y = w.height / 2;
        }
        c.vx = (random(w) - 0.5) * 110;
        c.vy = (random(w) - 0.5) * 110;
        c.color = '#fffffe';
        w.initCell?.(c, w.cells.length);
        w.cells.push(c);
    }
}

function step(w) {
    if (w.params.drag) {
        const keep = 1 - w.params.drag;
        for (const c of w.cells) {
            c.vx *= keep;
            c.vy *= keep;
            c.spin *= keep;
        }
    }
    if (!w.grows) {
        w.advance?.();
    }
    w.step(dt);
}

function parameterSpecs(w, [size, count, radius, gravity, restitution, substeps, drag = 0],
    extra = []) {
    const maxRadius = w.maxRadius ?? (w.grows ? 2 : Math.max(20, radius));
    return [
        ['world_size', size, 0, sizes.length - 1, 1],
        ['cell count', count, w.minCount ?? 1, w.maxCount ?? 10000, 1],
        ['cell size', radius, 0.25, maxRadius, w.grows ? 0.05 : 0.25],
        ...(w.grows ? [['render size', 2, 0.5, 8, 0.25]] : []),
        ...(substeps === undefined ? [] : [
            ['gravity', gravity, 0, 600, 1], ['restitution', restitution, 0, 1, 0.01],
            ['drag', drag, 0, 0.1, 0.001], ['XPBD substeps', substeps, 0, 20, 1]
        ]),
        ...extra
    ];
}

function syncPhysics(w) {
    const p = w.params;
    w.substeps = p['XPBD substeps'] || 1;
    w.contacts = p['XPBD substeps'] > 0;
    w.unconnectedGapScale = p['unconnected cell gap (× mean radius)'] ?? 0;
    const hops = p['minimum gap hops'] ?? 2;
    if (hops !== w.minGapHops) {
        w.minGapHops = hops;
        w.dockNeighbours.clear();
    }
    w.gravity = p.gravity;
    w.bounce = p.restitution;
}

function resetSystem(w, seed) {
    w.seed = seed ?? Math.floor(Math.random() * 4294967296);
    w.cells.length = 0;
    if (w.grows) {
        w.pixels = new Int32Array(w.params.world_size ** 2);
        w.startTime = Math.floor(random(w) * 1000);
        w.sketchFrame = w.phase = 0;
    }
    w.width = w.height = w.params.world_size;
    if (w.resetCells) {
        w.joints.length = 0;
        w.resetCells();
    } else {
        populate(w);
    }
}

function setupColourForces(colour, compareBookkeeping) {
    const colors = ['#fff', '#f00', '#ff9999', '#999', '#900'];
    const names = ['white', 'red', 'pink', 'grey', 'dark red'];
    const targets = names.map(a => names.map(b => a + ' → ' + b));
    colour.mainParams = ['colours', ...(compareBookkeeping ? ['bookkeeping'] : []),
        'lines', ...targets.flat()];
    colour.initCell = (c, i) => {
        c.group = i % colour.params.colours;
        c.color = colors[c.group];
        c.partners ??= [];
        c.touches = Array(colour.params.colours).fill(0);
        c.avoid = Array(colour.params.colours).fill(-1);
        c.aim = Array(colour.params.colours).fill(-1);
        c.free = Array(colour.params.colours).fill(0);
    };
    colour.changeParam = name => {
        if (name === 'colours') {
            colour.cells.forEach(colour.initCell);
        }
    };
    colour.onToggle = name => {
        if (name === 'bookkeeping') {
            for (const c of colour.cells) {
                c.partners.length = 0;
                c.aim.fill(-1);
            }
        }
    };
    colour.showControls = controls => {
        for (const [g, row] of targets.entries()) {
            for (const [j, name] of row.entries()) {
                controls.get(name)[0].parentElement.hidden =
                    Math.max(g, j) >= colour.params.colours;
            }
        }
    };
    colour.drawLinks = ctx => {
        if (!colour.params.lines) {
            return;
        }
        const paths = colors.map(() => new Path2D());
        for (const [id, c] of colour.cells.entries()) {
            for (const j of colour.params.bookkeeping ? c.partners : c.aim) {
                const other = colour.cells[j];
                if (!other || (colour.params.bookkeeping && j <= id)) {
                    continue;
                }
                const path = paths[c.group === other.group ? c.group : 0];
                path.moveTo(c.x, c.y);
                path.lineTo(other.x, other.y);
            }
        }
        for (const [group, path] of paths.entries()) {
            ctx.strokeStyle = colors[group];
            ctx.stroke(path);
        }
    };
    colour.advance = () => {
        const cells = colour.cells;
        const p = colour.params;
        const diameter = 2 * p['cell size'];
        const minTouch = diameter + p['min touch distance'];
        const touch = diameter + p['max touch distance'];
        const nearby = Math.max(minTouch, touch);
        const reach = p['search radius'];
        const bias = 0.75 * p['horizontal ↔ vertical'];
        const grid = colour.grid;
        grid.build(colour, Math.max(4, nearby, reach / 3));

        function distance2(a, b) {
            return (a.x - b.x) ** 2 + (a.y - b.y) ** 2;
        }

        function needsPull(a, b) {
            const d2 = distance2(a, b);
            return d2 >= minTouch * minTouch && d2 > touch * touch;
        }

        function steer(a, b, force) {
            const dx = b.x - a.x;
            const dy = b.y - a.y;
            const d = Math.hypot(dx, dy) || 1;
            a.vx += dx / d * force * dt;
            a.vy += dy / d * force * dt;
        }

        for (const [i, c] of cells.entries()) {
            if (!c.partners.length) {
                continue;
            }
            const kept = Array(p.colours).fill(0);
            c.partners.sort((a, b) => distance2(c, cells[a]) - distance2(c, cells[b]) || a - b);
            c.partners = c.partners.filter(j => {
                const b = cells[j];
                if (kept[b.group] < p[targets[c.group][b.group]]
                    && distance2(c, b) <= reach * reach) {
                    kept[b.group]++;
                    return true;
                }
                b.partners.splice(b.partners.indexOf(i), 1);
                return false;
            });
        }

        const tooClose = Array(p.colours).fill(-1);
        for (const [i, c] of cells.entries()) {
            tooClose.fill(-1);
            c.touches.fill(0);
            c.avoid.fill(-1);
            c.aim.fill(-1);
            for (let g = 0; g < p.colours; g++) {
                c.free[g] = p[targets[c.group][g]];
            }
            for (const j of c.partners) {
                const b = cells[j];
                const g = b.group;
                c.free[g]--;
                if (c.aim[g] < 0 && needsPull(c, b)) {
                    c.aim[g] = j;
                }
            }
            grid.visit(c, nearby, j => {
                const b = cells[j];
                const d2 = distance2(c, b);
                if (i === j) {
                    return;
                }
                const g = b.group;
                if (d2 < minTouch * minTouch
                    && (tooClose[g] < 0 || d2 < distance2(c, cells[tooClose[g]]))) {
                    tooClose[g] = j;
                }
                if (d2 > touch * touch) {
                    return;
                }
                c.touches[g]++;
                const prior = c.avoid[g];
                const wanted = c.partners.includes(j);
                if (prior < 0 || (c.partners.includes(prior) && !wanted)
                    || (wanted === c.partners.includes(prior) && d2 > distance2(c, cells[prior]))) {
                    c.avoid[g] = j;
                }
            });
            for (let g = 0; g < p.colours; g++) {
                if (c.touches[g] >= p[targets[c.group][g]]) {
                    c.aim[g] = -1;
                    c.free[g] = 0;
                }
                if (c.touches[g] <= p[targets[c.group][g]]) {
                    c.avoid[g] = -1;
                }
                const away = tooClose[g] >= 0 ? tooClose[g] : c.avoid[g];
                if (away >= 0) {
                    if (c.x === cells[away].x && c.y === cells[away].y) {
                        c.vx += (i < away ? -1 : 1) * p.repel * dt;
                    } else {
                        steer(c, cells[away], -p.repel);
                    }
                }
            }
        }

        for (const c of cells) {
            for (let g = 0; g < p.colours; g++) {
                if (c.aim[g] >= 0 || c.free[g] === 0) {
                    continue;
                }
                let best = Infinity;
                grid.visit(c, reach, j => {
                    const b = cells[j];
                    if (c === b || b.group !== g || c.partners.includes(j)
                        || (p.bookkeeping && b.free[c.group] === 0)) {
                        return;
                    }
                    const dx2 = (b.x - c.x) ** 2, dy2 = (b.y - c.y) ** 2;
                    const d2 = dx2 + dy2;
                    if (d2 > reach * reach) {
                        return;
                    }
                    if (!p.bookkeeping && !needsPull(c, b)) {
                        return;
                    }
                    const score = d2 + bias * (dx2 - dy2);
                    if (score <= best) {
                        c.aim[g] = j;
                        best = score;
                    }
                });
            }
        }
        for (const [i, c] of cells.entries()) {
            for (const j of c.aim) {
                if (j < 0) {
                    continue;
                }
                const b = cells[j];
                if (p.bookkeeping && !c.partners.includes(j)) {
                    if (i > j || b.aim[c.group] !== i) {
                        continue;
                    }
                    c.partners.push(j);
                    b.partners.push(i);
                }
                if (needsPull(c, b)) {
                    steer(c, b, p.attraction);
                }
            }
        }
    };

    const secondPreset = {
        'cell count': 2889, attraction: 500, repel: 72,
        'min touch distance': 1.1, 'max touch distance': 0, bookkeeping: false, lines: false
    };
    const specs = [['colours', 2, 1, colors.length, 1]];
    for (const [g, row] of targets.entries()) {
        specs.push(...row.map((name, j) => [name, g === j ? 2 : 0, 0, 6, 1]));
    }
    specs.push(
        ['attraction', 360, 0, 500, 1],
        ['repel', 200, 0, 400, 1],
        ['min touch distance', 0, 0, 10, 0.1],
        ['max touch distance', 1, 0, 10, 0.1],
        ['search radius', 26, 0, 256, 1],
        ['horizontal ↔ vertical', -1, -1, 1, 0.05]);
    if (compareBookkeeping) {
        specs.push(['bookkeeping', true]);
    }
    specs.push(['lines', compareBookkeeping]);
    const count = compareBookkeeping ? 2315 : secondPreset['cell count'];
    if (!compareBookkeeping) {
        for (const spec of specs) {
            spec[1] = secondPreset[spec[0]] ?? spec[1];
        }
    }
    return [2022, [256, count, 1.75, 0, 0, compareBookkeeping ? 7 : 2, 0.015], specs,
        compareBookkeeping ? secondPreset : null];
}

const turn = Math.PI * 2;
const sheetSteps = [[1, 0], [0, 1], [-1, 0], [0, -1]];
const typeColours = {
    body: ['ball colour', '#ffffff'], sparse: ['low-dock ball colour', '#999999'],
    strand: ['single-row colour', '#ffaaaa'], ribbon: ['double-row colour', '#ff3333'],
    triple: ['three-row colour', '#bb2255']
};

function drawDisc(ctx, x, y, radius, color) {
    ctx.beginPath();
    ctx.arc(x, y, radius, 0, turn);
    ctx.fillStyle = color;
    ctx.fill();
}

function drawDock(ctx, x, y, angle, radius, connected, mark = connected ? -0.55 * radius : 0) {
    const color = connected ? '#00f' : '#0f0';
    drawDisc(ctx, x, y, Math.max(1.2, radius * 0.18), color);
    if (mark) {
        ctx.strokeStyle = color;
        ctx.beginPath();
        ctx.moveTo(x, y);
        ctx.lineTo(x + mark * Math.cos(angle), y + mark * Math.sin(angle));
        ctx.stroke();
    }
}

function setupSystem(w, mode) {
    if (mode === 'single' || mode === 'bounce') {
        w.centerFirstCell = true;
        w.maxCount = 1000;
        w.maxRadius = 200;
    }
    if (mode === 'single') {
        w.initCell = c => {
            c.vx = c.vy = 0;
        };
        w.step = () => {};
        return [2019, [256, 1, 30]];
    }
    if (mode === 'bounce' || mode === 'pit') {
        function updateColour(c) {
            const weight = 2 / (w.params['smoothing frames'] + 1);
            const vx = c.colourVx ?? c.vx;
            const vy = c.colourVy ?? c.vy;
            c.colourVx = vx + (c.vx - vx) * weight;
            c.colourVy = vy + (c.vy - vy) * weight;
            const speed = Math.max(0.01, Math.hypot(c.colourVx, c.colourVy));
            const right = Math.max(0, c.colourVx / speed);
            const up = Math.max(0, -c.colourVy / speed);
            const shade = Math.round(255 * (1 - right) * (1 - 0.5 * up));
            c.color = `rgb(255, ${shade}, ${shade})`;
        }
        w.initCell = c => {
            if (mode === 'bounce') {
                c.vx = c.vy = 0;
            }
            updateColour(c);
        };
        w.advance = () => w.cells.forEach(updateColour);
        const smoothing = [['smoothing frames', 8, 1, 60, 1]];
        return mode === 'bounce' ? [2020, [256, 1, 30, 240, 1, 4], smoothing]
            : [2021, [512, 1000, 6, 300, 0.97, 4], smoothing];
    }
    if (mode === 'colour-forces' || mode === 'colour' || mode === 'similar-colour') {
        return setupColourForces(w, mode === 'colour');
    }
    const behaviour = mode === 'dock-string-behaviour';
    if (behaviour) {
        mode = 'dock-string';
    }
    const setups = {docks: [1, 2028], 'dock-string': [behaviour ? 10 : 5, 2029],
        'dock-range': [16, 2030],
        division: [10000, 2032], 'oriented-sheet': [512, 2033], 'differential-sheet': [10000, 2034],
        'dividing-string': [1870, 2035], 'oriented-mesh': [536, 2036],
        'interior-division': [100, 2037], 'interior-strain': [100, 2037], 'grow-hair': [1000, null]};
    if (!Object.hasOwn(setups, mode)) {
        throw new RangeError('Unknown growth system: ' + mode);
    }
    const [count, seed] = setups[mode];
    w.fixedCount = mode === 'docks';
    const string = mode === 'dock-string';
    w.countLabel = string ? 'cell count' : 'max cell count';
    if (string) {
        w.maxCount = 100;
    }
    const fromColumn = mode === 'dividing-string';
    const fixedSheet = mode === 'differential-sheet';
    const differential = fixedSheet || fromColumn;
    const oriented = mode === 'oriented-sheet';
    const mesh = mode === 'oriented-mesh';
    const sheet = differential || oriented || mesh;
    const hairDemo = mode === 'grow-hair';
    const referenceRadius = 5.5;
    const strain = mode === 'interior-strain' || hairDemo;
    const divisionPair = mode === 'interior-division' || mode === 'interior-strain';
    const interior = divisionPair || hairDemo;
    const rangeDemo = mode === 'dock-range';
    const search = rangeDemo || interior;
    const growing = mode === 'division' || oriented || mesh || fromColumn || interior;
    const radii = {docks: 28, division: 9.25, 'dock-range': 14,
        'dock-string': behaviour ? 12.75 : 12};
    const radius = sheet ? 4 : (radii[mode] ?? 8);
    const gaps = {division: 7.75, 'dock-string': behaviour ? 8 : 5, 'dividing-string': 0,
        'differential-sheet': 0.5};
    const extra = [['dock gap', gaps[mode] ?? 3, 0, 10, 0.25]];
    if (divisionPair) {
        extra.push(['starting side length', 5, 3, 9, 2]);
    }
    if (string) {
        extra.push(['angular acceleration', behaviour ? 639.4 : 0, -2000, 2000, 0.1]);
    }
    if (hairDemo) {
        extra.unshift(['hair strands', 19, 0, 64, 1],
            ['hair curl (°)', 36, 0, 40, 1],
            ['min strand growth time (s)', 4, 0, 60, 0.5],
            ['max strand growth time (s)', 35, 0, 60, 0.5],
            ['max connection age (s)', 10, 0, 30, 0.25],
            ...Object.values(typeColours));
    }
    if (mode === 'docks' || search) {
        extra.push(['docks', 4, 1, 12, 1]);
    }
    if (mode !== 'docks') {
        const gapLabel = 'unconnected cell gap (× mean radius)';
        const gapScale = mode === 'division' ? 1 : oriented || mesh ? 2 : fixedSheet ? 1.6
            : fromColumn ? 2.65 : (search || behaviour ? 0 : 3);
        extra.push([gapLabel, gapScale, 0, 5, 0.05],
            ['minimum gap hops', behaviour ? 2 : 3, 2, 6, 1]);
        const alignment = divisionPair ? 0.44 : behaviour ? 0.43 : string || rangeDemo ? 0.5
            : fixedSheet ? 0.87 : 1;
        extra.push(['dock alignment', alignment, 0, 1, 0.01]);
    }
    if (search) {
        w.maxCount = hairDemo ? 5000 : (rangeDemo ? 20 : 100);
        extra.push(['connection range', divisionPair ? 16 : interior ? 7 : 24, 2, 60, 1],
            ['connection angle', divisionPair ? 55 : 35, 5, 85, 1]);
    }
    if (strain) {
        extra.push(['strain threshold', divisionPair ? 0.45 : 0.95, 0.05, 3, 0.05]);
    }
    if (mesh) {
        extra.push(['starting width', 4, 1, 8, 1]);
    }
    if (growing) {
        const interval = divisionPair ? 0.7 : oriented || mesh ? 0.05 : fromColumn ? 0.15 : 1;
        extra.push(['division interval', interval, 0.05, 2, 0.05]);
        if (hairDemo) {
            extra.push(['max divisions per turn', 1, 0, 100, 1]);
        }
        if (sheet) {
            extra.push(['division direction', fromColumn ? -180 : 0, -180, 180, 1]);
        }
    }
    if (differential) {
        if (!fromColumn) {
            extra.push(['sheet length', 64, 1, 100, 1]);
        }
        extra.push(['sheet width', fromColumn ? 8 : 4, 1, 8, 1],
            ['min cell size', 1, 0.5, 10, 0.25],
            ['max cell size', fromColumn ? 6.25 : 5.25, 0.5, 10, 0.25]);
    }

    function contactDock(c, heading) {
        const n = c.docks.length;
        const index = Math.round((heading - c.angle) * n / turn);
        return (index % n + n) % n;
    }

    function makeDocks(r, type) {
        const count = w.params.docks || 4;
        const n = type === 'strand' ? 2 : type === 'ribbon' || type === 'triple' ? 4
            : type === 'sparse' ? Math.ceil(count / 2) : count;
        return Array.from({length: n}, (_, k) => {
            const a = turn * k / n;
            return {angle: a, offset: [r * Math.cos(a), r * Math.sin(a)], joint: null};
        });
    }

    function cell(x, y, col, row, newborn = false, hairScale = 0, type = 'body') {
        const r = w.params['cell size'] * (hairScale || 1) * (newborn ? 0.6 : 1);
        const c = new Cell(x, y, r);
        c.col = col;
        c.row = row;
        c.bornAt = w.time;
        c.age = newborn ? 0 : 1;
        c.color = hairDemo ? w.params[typeColours[type][0]] : '#fff';
        c.hair = hairScale > 0;
        c.sizeScale = hairScale || 1;
        c.type = type;
        c.docks = makeDocks(r, type);
        w.cells.push(c);
        return c;
    }

    function acceptsConnections(c) {
        return !hairDemo || w.time - c.bornAt < w.params['max connection age (s)'];
    }

    function jointCompliance() {
        if (hairDemo) {
            // Inverse mass scales as 1/r². Keep compliance in the same ratio to solver weight.
            return 0.0003 * (referenceRadius / w.params['cell size']) ** 2;
        }
        return 0.000002;
    }

    function connect(a, ia, b, ib) {
        const da = a.docks[ia], db = b.docks[ib];
        const joint = {a, b, da, db, anchorA: da.offset, anchorB: db.offset,
            length: w.params['dock gap'], alignment: w.params['dock alignment'],
            compliance: jointCompliance()};
        da.joint = db.joint = joint;
        w.dockNeighbours.clear();
        w.joints.push(joint);
    }

    // Unequal side lengths bend the strip.
    function sheetCell(col, row, parent) {
        const p = w.params;
        const pitch = 2 * p['cell size'] + p['dock gap'];
        const centreCol = (w.initialColumns - 1) / 2;
        let x = w.width / 2 + (col - centreCol) * pitch;
        const rows = Math.min(p['starting width'] ?? p['sheet width'] ?? 1, p['cell count']);
        let y = w.height / 2 + (row - (rows - 1) / 2) * pitch;
        const left = w.sheetCells.get((col - 1) + ',' + row);
        const up = w.sheetCells.get(col + ',' + (row - 1));
        const neighbour = left || up;
        if (parent) {
            const a = parent.angle + p['division direction'] * Math.PI / 180;
            parent.age = 0;
            x = parent.x + pitch * 0.55 * Math.cos(a);
            y = parent.y + pitch * 0.55 * Math.sin(a);
        } else if (neighbour) {
            const a = neighbour.angle + (left ? 0 : Math.PI / 2);
            x = neighbour.x + pitch * Math.cos(a);
            y = neighbour.y + pitch * Math.sin(a);
        }
        const c = cell(x, y, col, row, !!parent);
        c.angle = parent?.angle ?? neighbour?.angle ?? 0;
        w.sheetCells.set(col + ',' + row, c);
        for (const [dock, [dx, dy]] of sheetSteps.entries()) {
            const neighbour = w.sheetCells.get((col - dx) + ',' + (row - dy));
            if (neighbour) {
                connect(neighbour, dock, c, (dock + 2) % 4);
            }
        }
        // One diagonal per square resists shear while its two sides grow at different rates.
        for (const offset of [-1, 1]) {
            const corner = w.sheetCells.get((col + offset) + ',' + (row + offset));
            if (corner) {
                w.joints.push({a: corner, b: c, anchorA: [0, 0], anchorB: [0, 0],
                    length: Math.SQRT2 * pitch, compliance: 0.00001});
            }
        }
    }

    function rangeCell() {
        const r = w.params['cell size'];
        const x = r + random(w) * (w.width - 2 * r);
        const y = r + random(w) * (w.height - 2 * r);
        const c = cell(x, y, w.cells.length, 0);
        const heading = turn * random(w);
        c.vx = 5 * Math.cos(heading);
        c.vy = 5 * Math.sin(heading);
        c.angle = w.cells.length % 2 ? 0.15 : -0.15;
    }

    w.changeParam = (name, previous) => {
        const p = w.params;
        if (name === 'min strand growth time (s)') {
            p['max strand growth time (s)'] = Math.max(p[name], p['max strand growth time (s)']);
        } else if (name === 'max strand growth time (s)') {
            p['min strand growth time (s)'] = Math.min(p[name], p['min strand growth time (s)']);
        }
        if (hairDemo && name.endsWith(' colour')) {
            for (const c of w.cells) {
                c.color = p[typeColours[c.type][0]];
            }
            return;
        }
        if (name === 'starting side length') {
            resetSystem(w, seed);
            return;
        }
        if (hairDemo && name === 'cell size') {
            const scale = p[name] / previous;
            const gap = p['dock gap'];
            const pitch = (2 * p[name] + gap) / (2 * previous + gap);
            const seen = new Set();
            for (const start of w.cells) {
                if (seen.has(start)) {
                    continue;
                }
                const group = [start];
                seen.add(start);
                let cx = 0, cy = 0;
                for (const c of group) {
                    cx += c.x;
                    cy += c.y;
                    for (const d of c.docks) {
                        const j = d.joint;
                        if (j) {
                            const b = j.a === c ? j.b : j.a;
                            if (!seen.has(b)) {
                                seen.add(b);
                                group.push(b);
                            }
                        }
                    }
                }
                cx /= group.length;
                cy /= group.length;
                for (const c of group) {
                    c.x = cx + (c.x - cx) * pitch;
                    c.y = cy + (c.y - cy) * pitch;
                    c.radius *= scale;
                    c.vx *= pitch;
                    c.vy *= pitch;
                    for (const d of c.docks) {
                        d.offset[0] *= scale;
                        d.offset[1] *= scale;
                    }
                }
            }
            for (const j of w.joints) {
                j.compliance = jointCompliance();
            }
        }
        if (name === 'docks') {
            for (const c of w.cells) {
                c.docks = makeDocks(c.radius, c.type);
            }
            w.joints = w.joints.filter(j => {
                const da = j.a.docks[contactDock(j.a, j.a.angle + j.da.angle)];
                const db = j.b.docks[contactDock(j.b, j.b.angle + j.db.angle)];
                if (da.joint || db.joint) {
                    return false;
                }
                da.joint = db.joint = j;
                j.da = da;
                j.db = db;
                j.anchorA = da.offset;
                j.anchorB = db.offset;
                return true;
            });
            w.dockNeighbours.clear();
        }
        if (!['cell count', 'sheet width', 'sheet length', 'hair strands'].includes(name)) {
            return;
        }
        const width = p['sheet width'];
        let n = p['cell count'];
        if (differential) {
            const cols = fromColumn ? w.cells.at(-1).col + 1 : p['sheet length'];
            n = Math.min(n, cols * width);
            if (fromColumn && name === 'cell count') {
                n = Math.min(n, w.cells.length);
            }
        }
        const trim = name === 'hair strands'
            ? new Set(w.cells.filter(c => c.strand === c).slice(p[name])) : null;
        const removed = new Set(w.cells.filter((c, i) => differential
            ? c.row >= width || c.col * width + c.row >= n : i >= n || trim?.has(c.strand)));
        if (trim) {
            for (const c of w.cells) {
                if (removed.has(c.growthParent)) {
                    removed.add(c);
                }
            }
        }
        if (removed.size) {
            w.dockNeighbours.clear();
            w.cells = w.cells.filter(c => !removed.has(c));
            w.joints = w.joints.filter(j => {
                if (!removed.has(j.a) && !removed.has(j.b)) {
                    return true;
                }
                if (j.da) {
                    j.da.joint = j.db.joint = null;
                }
                return false;
            });
            if (sheet) {
                for (const c of removed) {
                    w.sheetCells.delete(c.col + ',' + c.row);
                }
            }
            if (removed.has(w.dragging)) {
                w.dragging = null;
            }
        }
        if (differential) {
            for (let i = 0; i < n; i++) {
                const col = Math.floor(i / width), row = i % width;
                if (!w.sheetCells.has(col + ',' + row)) {
                    sheetCell(col, row);
                }
            }
            if (name === 'sheet width') {
                w.cells.sort((a, b) => a.col - b.col || a.row - b.row);
            }
            return;
        }
        while (!growing && w.cells.length < n) {
            if (search) {
                rangeCell();
            } else {
                const tail = w.cells.at(-1);
                const pitch = tail.radius + p['cell size'] + p['dock gap'];
                const c = cell(tail.x + pitch * Math.cos(tail.angle),
                    tail.y + pitch * Math.sin(tail.angle), w.cells.length, 0);
                c.angle = tail.angle;
                c.vx = tail.vx;
                c.vy = tail.vy;
                c.spin = tail.spin;
                connect(tail, 0, c, 2);
            }
        }
    };
    w.resetCells = () => {
        w.dockNeighbours.clear();
        const p = w.params, n = p['cell count'], r = p['cell size'];
        w.time = w.lastBirth = 0;
        w.dragging = null;
        if (sheet) {
            w.sheetCells = new Map();
            const rows = Math.min(n, p['starting width'] ?? p['sheet width'] ?? 1);
            w.initialColumns = Math.min(p['sheet length'] ?? 1, Math.ceil(n / rows));
            for (let col = 0; col < w.initialColumns; col++) {
                for (let row = 0; row < rows && w.cells.length < n; row++) {
                    sheetCell(col, row);
                }
            }
            return;
        }
        const pitch = 2 * r + p['dock gap'];
        if (interior) {
            w.tears = [];
            if (hairDemo) {
                w.divisionTurn = 0;
                const centre = cell(w.width / 2, w.height / 2, 0, 0);
                centre.ball = centre;
                centre.lastBallDivision = 0;
                const sides = Math.min(6, p.docks);
                for (let i = 0; i < sides && w.cells.length < n; i++) {
                    const slot = Math.floor(i * p.docks / sides);
                    const angle = centre.docks[slot].angle;
                    const rim = cell(centre.x + pitch * Math.cos(angle),
                        centre.y + pitch * Math.sin(angle), 0, 0);
                    rim.ball = centre;
                    rim.angle = angle + Math.PI;
                    connect(centre, slot, rim, 0);
                }
                return;
            }
            const side = p['starting side length'], middle = (side - 1) / 2;
            const sites = Array.from({length: side * side}, (_, i) =>
                [i % side - middle, Math.floor(i / side) - middle]);
            sites.sort(([x, y], [u, v]) => x * x + y * y - u * u - v * v);
            for (const [col, row] of sites.slice(0, n)) {
                cell(w.width / 2 + col * pitch, w.height / 2 + row * pitch, col, row);
            }
            for (const a of w.cells) {
                for (let side = 0; side < 2; side++) {
                    const [dx, dy] = sheetSteps[side];
                    const b = w.cells.find(c => c.col === a.col + dx && c.row === a.row + dy);
                    if (!b) {
                        continue;
                    }
                    const angle = side * Math.PI / 2;
                    const da = contactDock(a, angle), db = contactDock(b, angle + Math.PI);
                    if (!a.docks[da].joint && !b.docks[db].joint) {
                        connect(a, da, b, db);
                    }
                }
            }
            return;
        }
        const count = mode === 'division' ? 1 : n;
        for (let j = 0; j < count; j++) {
            if (search) {
                rangeCell();
                continue;
            }
            const x = w.width / 2 + (j - (count - 1) / 2) * pitch;
            const c = cell(x, w.height / 2, j, 0);
            if (string) {
                c.angle = Math.PI / 8;
                if (j) {
                    connect(w.cells[j - 1], 0, c, Math.floor(c.docks.length / 2));
                }
            }
        }
    };

    w.advance = () => {
        const p = w.params, cells = w.cells;
        const limit = p['cell count'];
        w.time += dt;
        if (growing && cells.length < limit && w.time - w.lastBirth >=
            p['division interval']) {
            w.lastBirth = w.time;
            if (mode === 'division') {
                const parent = cells[cells.length - 1];
                const a = turn * random(w);
                let slot = 0, best = -Infinity;
                for (const [k, dock] of parent.docks.entries()) {
                    const alignment = Math.cos(parent.angle + dock.angle - a);
                    if (!dock.joint && alignment > best) {
                        slot = k;
                        best = alignment;
                    }
                }
                const child = cell(parent.x + parent.radius * Math.cos(a),
                    parent.y + parent.radius * Math.sin(a), parent.col + 1, 0, true);
                parent.age = 0;
                child.angle = a;
                connect(parent, slot, child, 2);
            } else if (hairDemo) {
                w.divisionTurn++;
                const minTime = p['min strand growth time (s)'];
                const timeRange = p['max strand growth time (s)'] - minTime;
                function strandCanGrow(root) {
                    return w.time - root.bornAt < minTime + root.growthFraction * timeRange;
                }
                const sites = [], divided = new Set();
                const sizes = new Map(), roots = new Map();
                let strands = 0;
                for (const c of cells) {
                    if (c.ball) {
                        sizes.set(c.ball, (sizes.get(c.ball) ?? 0) + 1);
                    }
                    if (c.strand === c) {
                        const ball = c.growthParent.ball;
                        roots.set(ball, (roots.get(ball) ?? 0) + 1);
                        strands++;
                    }
                    if (!acceptsConnections(c)) {
                        continue;
                    }
                    for (const [slot, dock] of c.docks.entries()) {
                        const lateral = c.docks.length === 4 &&
                            (slot === 1 || (c.type === 'triple' && slot === 3));
                        if (!dock.joint && !c.side && (!c.hair || slot === 0 || lateral)) {
                            sites.push({parent: c, slot});
                        }
                    }
                }
                const budget = Math.min(p['max divisions per turn'], limit - cells.length);
                while (sites.length && divided.size < budget) {
                    const i = Math.floor(random(w) * sites.length);
                    const {parent, slot} = sites[i];
                    sites[i] = sites[sites.length - 1];
                    sites.pop();
                    if (divided.has(parent)) {
                        continue;
                    }
                    // Give a ball time to fill out before its surface sprouts strands.
                    const ball = parent.ball, size = sizes.get(ball);
                    const rootCount = roots.get(ball) ?? 0;
                    const firstSprout = ball === cells[0] ? 14 : 4;
                    const sprout = !parent.strand && strands < p['hair strands'] &&
                        size >= firstSprout + 6 * rootCount && random(w) < 0.2;
                    const side = parent.hair && slot !== 0;
                    const body = ball && !sprout && (!parent.strand || slot !== 0);
                    if (body && (size >= 32 || w.divisionTurn - ball.lastBallDivision < 3)) {
                        continue;
                    }
                    if (!body && !sprout && (!parent.strand || (slot !== 0 && !side) ||
                        !strandCanGrow(parent.strand))) {
                        continue;
                    }
                    const hairScale = body ? 0
                        : sprout ? 1 - 0.2 * (strands % 3) : parent.strand.sizeScale;
                    const angle = parent.angle + parent.docks[slot].angle;
                    // A newborn bundle cell can fit into a crowded crossing before it grows.
                    const r = p['cell size'] * (body && ball !== cells[0] ? 0.6 : hairScale || 1);
                    const pitch = parent.radius + r + p['dock gap'];
                    const x = parent.x + pitch * Math.cos(angle);
                    const y = parent.y + pitch * Math.sin(angle);
                    const pitchAdult = 2 * p['cell size'] + p['dock gap'];
                    if (body && Math.hypot(x - ball.x, y - ball.y) >
                        pitchAdult * (0.65 * Math.sqrt(size) + 0.6)) {
                        continue;
                    }
                    if (x < r || x > w.width - r || y < r || y > w.height - r ||
                        cells.some(b => b !== parent && Math.hypot(b.x - x, b.y - y)
                            < (b.radius + r) * (body ? 0.92 : 1))) {
                        continue;
                    }
                    let type = body ? ball.type : parent.strand?.type;
                    if (sprout) {
                        const roll = p.docks >= 4 ? random(w) : 1;
                        type = roll < 0.75 ? 'ribbon' : roll < 0.9 ? 'triple' : 'strand';
                    }
                    const child = cell(x, y, 0, 0, true, hairScale, type);
                    const back = side ? 4 - slot : Math.floor(child.docks.length / 2);
                    child.angle = angle + Math.PI - child.docks[back].angle;
                    child.growthParent = parent;
                    connect(parent, slot, child, back);
                    divided.add(parent);
                    if (body) {
                        child.ball = ball;
                        ball.lastBallDivision = w.divisionTurn;
                    } else {
                        child.strand = parent.strand ?? child;
                        child.side = side;
                        if (!side) {
                            child.strand.lastExtension = w.divisionTurn;
                        }
                        if (sprout) {
                            child.launchAngle = (2 * random(w) - 1) * Math.PI / 3;
                            child.growthFraction = random(w);
                            child.curlSign = strands % 2 ? -1 : 1;
                            roots.set(ball, rootCount + 1);
                            strands++;
                        }
                    }
                }
                // A blocked tip can still lengthen its strand by dividing an interior segment.
                if (divided.size < budget) {
                    const links = w.joints.filter(j => j.a.hair && j.b.hair &&
                        !j.a.side && !j.b.side && j.a.strand === j.b.strand &&
                        strandCanGrow(j.a.strand) &&
                        acceptsConnections(j.a) && acceptsConnections(j.b) &&
                        j.da === j.a.docks[0] && j.db === j.b.docks[j.b.docks.length / 2] &&
                        w.divisionTurn - j.a.strand.lastExtension >= 3);
                    while (links.length && divided.size < budget) {
                        const i = Math.floor(random(w) * links.length), j = links[i];
                        links[i] = links[links.length - 1];
                        links.pop();
                        const {a, b} = j, root = a.strand;
                        if (divided.has(a) || root.lastExtension === w.divisionTurn) {
                            continue;
                        }
                        const c = cell((a.x + b.x) / 2, (a.y + b.y) / 2,
                            0, 0, true, root.sizeScale, root.type);
                        c.strand = root;
                        c.growthParent = a;
                        c.angle = Math.atan2(b.y - a.y, b.x - a.x);
                        c.vx = (a.vx + b.vx) / 2;
                        c.vy = (a.vy + b.vy) / 2;
                        const back = c.docks.length / 2;
                        j.b = c;
                        j.db = c.docks[back];
                        j.anchorB = j.db.offset;
                        j.db.joint = j;
                        connect(c, 0, b, b.docks.length / 2);
                        divided.add(a);
                        root.lastExtension = w.divisionTurn;
                    }
                }
            } else if (divisionPair) {
                const parent = cells[0], slot = Math.floor(random(w) * parent.docks.length);
                const a = parent.angle + parent.docks[slot].angle;
                const r = parent.radius / 2;
                w.joints = w.joints.filter(j => {
                    if (j.a !== parent && j.b !== parent) {
                        return true;
                    }
                    j.da.joint = j.db.joint = null;
                    return false;
                });
                const offset = 2 * r + p['dock gap'];
                const child = cell(parent.x + offset * Math.cos(a),
                    parent.y + offset * Math.sin(a), 0, 0, true);
                child.angle = parent.angle;
                const back = contactDock(child, a + Math.PI);
                child.angle = a + Math.PI - child.docks[back].angle;
                connect(parent, slot, child, back);
                parent.radius = child.radius = r;
                parent.age = 0;
            } else if (fromColumn) {
                const width = p['sheet width'];
                const col = Math.floor(cells.length / width);
                for (let row = cells.length % width; row < width && cells.length < limit; row++) {
                    sheetCell(col, row, w.sheetCells.get((col - 1) + ',' + row));
                }
            } else {
                const dock = (Math.round(p['division direction'] / 90) + 4) % 4;
                const [dx, dy] = sheetSteps[dock];
                const edge = cells.filter(c => !c.docks[dock].joint);
                for (const parent of edge) {
                    if (cells.length === limit) {
                        break;
                    }
                    sheetCell(parent.col + dx, parent.row + dy, parent);
                }
            }
        }

        for (const c of cells) {
            c.age += dt;
            const fraction = c.row / Math.max(1, (p['sheet width'] || 1) - 1);
            const rowSize = differential
                ? p['min cell size'] + fraction * (p['max cell size'] - p['min cell size'])
                : radius;
            const adult = p['cell size'] * c.sizeScale * (rowSize / radius);
            const target = growing ? adult * Math.min(1, 0.6 + c.age) : adult;
            if (!hairDemo) {
                c.color = growing && c.age < 0.35 ? '#f00' : '#fff';
            }
            c.radius += (target - c.radius) * (1 - Math.exp(-3 * dt));
            if (c.hair) {
                // Bend the forward dock as the cell matures. The back dock stays in place.
                c.docks[0].angle = (c.launchAngle ?? 0)
                    + c.strand.curlSign * p['hair curl (°)'] * Math.PI / 180
                    * Math.min(1, c.age / 0.45);
            }
            if (w.dragging !== c) {
                c.invMass = 1 / (c.radius * c.radius);
                c.invInertia = 2 * c.invMass * c.invMass;
            }
            for (const dock of c.docks) {
                dock.offset[0] = c.radius * Math.cos(dock.angle);
                dock.offset[1] = c.radius * Math.sin(dock.angle);
            }
        }

        if (string) {
            const middle = cells[Math.floor(cells.length / 2)];
            if (middle !== w.dragging) {
                middle.spin += p['angular acceleration'] * dt;
            }
        }

        for (const j of w.joints) {
            if (j.da) {
                j.length = p['dock gap'];
                j.alignment = p['dock alignment'];
            } else {
                j.length = Math.SQRT2 * (j.a.radius + j.b.radius + p['dock gap']);
            }
        }
        if (search) {
            const range = p['connection range'];
            const cosine = Math.cos(p['connection angle'] * Math.PI / 180);
            if (strain) {
                w.tears = w.tears.filter(t => w.time - t.time < 0.5);
                w.joints = w.joints.filter(j => {
                    const [ax, ay] = j.a.worldPoint(j.anchorA);
                    const [bx, by] = j.b.worldPoint(j.anchorB);
                    const d = Math.hypot(bx - ax, by - ay);
                    j.strain = Math.max(0, d - j.length) / (j.a.radius + j.b.radius + j.length);
                    if (j.strain <= p['strain threshold']) {
                        return true;
                    }
                    w.tears.push({ax, ay, bx, by, time: w.time});
                    j.da.joint = j.db.joint = null;
                    w.dockNeighbours.clear();
                    return false;
                });
            }
            const largest = cells.reduce((r, c) => Math.max(r, c.radius), 0);
            const centres = hairDemo && p.docks >= 3
                ? cells.filter(c => c.ball === c) : null;
            w.grid.build(w, 2 * largest + range);
            for (const [i, a] of cells.entries()) {
                const openA = acceptsConnections(a);
                w.grid.visit(a, a.radius + largest + range, j => {
                    const b = cells[j];
                    if (j <= i || a === w.dragging || b === w.dragging) {
                        return;
                    }
                    const gap = Math.hypot(b.x - a.x, b.y - a.y) - a.radius - b.radius;
                    if (gap > range) {
                        return;
                    }
                    // Two strands meeting can seed one ball, with room to grow around it.
                    if (centres && a.hair && b.hair && a.strand !== b.strand &&
                        gap <= 0.1 * Math.min(a.radius, b.radius)) {
                        // A young cell can bud against an older strand without bonding to it.
                        const bud = a === a.strand || (b !== b.strand && b.bornAt >= a.bornAt)
                            ? b : a;
                        if (bud !== bud.strand && acceptsConnections(bud) &&
                            p.docks >= bud.docks.length &&
                            centres.every(c =>
                            Math.hypot(c.x - bud.x, c.y - bud.y) > 8 * p['cell size'])) {
                            bud.ball = bud;
                            bud.hair = false;
                            bud.side = false;
                            bud.sizeScale = 1;
                            bud.lastBallDivision = w.divisionTurn;
                            centres.push(bud);
                            // Keep occupied strand docks when the cell becomes a ball centre.
                            const old = bud.docks;
                            bud.type = Math.ceil(p.docks / 2) > old.length && random(w) < 0.5
                                ? 'sparse' : 'body';
                            bud.color = p[typeColours[bud.type][0]];
                            bud.docks = makeDocks(bud.radius, bud.type);
                            for (const [k, dock] of old.entries()) {
                                bud.docks[Math.floor(k * bud.docks.length / old.length)] = dock;
                            }
                        }
                    }
                    if (!openA || !acceptsConnections(b)) {
                        return;
                    }
                    for (const [ia, da] of a.docks.entries()) {
                        if (da.joint) {
                            continue;
                        }
                        const [ax, ay] = a.worldPoint(da.offset);
                        const ta = a.angle + da.angle;
                        for (const [ib, db] of b.docks.entries()) {
                            if (db.joint) {
                                continue;
                            }
                            const [bx, by] = b.worldPoint(db.offset);
                            const dx = bx - ax, dy = by - ay, d = Math.hypot(dx, dy);
                            const tb = b.angle + db.angle;
                            if (d > range || (d === 0 && Math.cos(ta - tb) > -cosine) ||
                                dx * Math.cos(ta) + dy * Math.sin(ta) < d * cosine ||
                                -dx * Math.cos(tb) - dy * Math.sin(tb) < d * cosine) {
                                continue;
                            }
                            connect(a, ia, b, ib);
                            break;
                        }
                    }
                });
            }
        }

    };

    w.drawLinks = ctx => {
        ctx.lineWidth = 1.5;
        ctx.strokeStyle = '#f00';
        ctx.beginPath();
        for (const j of w.joints) {
            if (j.da) {
                ctx.moveTo(...j.a.worldPoint(j.anchorA));
                ctx.lineTo(...j.b.worldPoint(j.anchorB));
            }
        }
        ctx.stroke();
        if (search) {
            const half = w.params['connection angle'] * Math.PI / 180;
            const range = w.params['connection range'];
            ctx.fillStyle = 'rgba(160,160,160,0.32)';
            for (const c of w.cells) {
                if (!acceptsConnections(c)) {
                    continue;
                }
                for (const d of c.docks) {
                    const [x, y] = c.worldPoint(d.offset), a = c.angle + d.angle;
                    ctx.beginPath();
                    ctx.moveTo(x, y);
                    ctx.arc(x, y, range, a - half, a + half);
                    ctx.closePath();
                    ctx.fill();
                }
            }
        }
    };
    w.drawOverlay = ctx => {
        for (const c of w.cells) {
            for (const d of c.docks) {
                const [x, y] = c.worldPoint(d.offset), a = c.angle + d.angle;
                drawDock(ctx, x, y, a, c.radius, d.joint, mode === 'docks' ? 5 : undefined);
            }
        }
        if (strain) {
            for (const j of w.joints) {
                const load = Math.min(1, (j.strain || 0) / w.params['strain threshold']);
                const shade = Math.round(255 * (1 - load));
                const [ax, ay] = j.a.worldPoint(j.anchorA);
                const [bx, by] = j.b.worldPoint(j.anchorB);
                ctx.strokeStyle = `rgb(255,${shade},${shade})`;
                ctx.lineWidth = 1 + 2 * load;
                ctx.beginPath();
                ctx.moveTo((ax + j.a.x) / 2, (ay + j.a.y) / 2);
                ctx.lineTo((bx + j.b.x) / 2, (by + j.b.y) / 2);
                ctx.stroke();
            }
            for (const t of w.tears) {
                ctx.strokeStyle = `rgba(255,0,0,${1 - (w.time - t.time) / 0.5})`;
                ctx.lineWidth = 3;
                ctx.beginPath();
                ctx.moveTo(t.ax, t.ay);
                ctx.lineTo(t.bx, t.by);
                ctx.stroke();
            }
        }
    };

    const settings = behaviour ? [64, 1, 8, 0.01]
        : string ? [0, 1, 8, 0]
        : divisionPair ? [0, 0.2, 10, 0.1]
        : [0, fromColumn ? 1 : 0, fixedSheet ? 8 : 5, rangeDemo ? 0 : 0.06];
    const cellSize = fixedSheet ? 3.5 : fromColumn ? 2 : radius;
    const base = hairDemo ? [256, count, 3.25, 0, 0.21, 5, 0]
        : [fixedSheet ? 512 : 256, count, cellSize, ...settings];
    if (hairDemo) {
        const defaults = {'dock gap': 0.25, docks: 8, 'dock alignment': 0.25,
            'connection range': 4, 'strain threshold': 2.3, 'division interval': 0.05,
            'max divisions per turn': 33};
        for (const spec of extra) {
            spec[1] = defaults[spec[0]] ?? spec[1];
        }
    }
    return [seed, base, extra];
}

function createSystem(mode = 'grow-hair', params = {}) {
    const w = new World(512, 512);
    const [seed, base, extra] = setupSystem(w, mode);
    w.params = Object.fromEntries(parameterSpecs(w, base, extra).map(([key, value]) =>
        [key, value]));
    Object.assign(w.params, params);
    resetSystem(w, seed);
    syncPhysics(w);
    return w;
}

if (typeof module !== 'undefined' && module.exports) {
    module.exports = {Cell, World, createSystem, step};
}
