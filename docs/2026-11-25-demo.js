const canvases = Array.from(document.querySelectorAll('canvas[aria-labelledby]'));
const worlds = canvases.map(() => new World(512, 512));
const divisionPanels = new Map();
const mainParams = {
    single: ['cell size', 'cell count'],
    bounce: ['gravity', 'restitution'],
    pit: ['cell count', 'cell size', 'gravity', 'restitution'],
    docks: ['docks', 'cell size'],
    'dock-string': ['cell count', 'dock gap', 'dock alignment'],
    'dock-string-behaviour': ['cell count', 'dock gap', 'dock alignment',
        'angular acceleration', 'gravity'],
    division: ['division interval'],
    'oriented-sheet': ['division direction', 'division interval'],
    'oriented-mesh': ['starting width', 'division direction'],
    'differential-sheet': ['min cell size', 'max cell size', 'sheet length', 'sheet width'],
    'dividing-string': ['sheet width', 'min cell size', 'max cell size', 'division interval'],
    'dock-range': ['connection range', 'connection angle', 'docks'],
    'interior-division': ['division interval', 'connection range', 'connection angle', 'docks'],
    'interior-strain': ['strain threshold', 'division interval', 'connection range',
        'connection angle', 'docks'],
    'grow-hair': ['hair strands', 'hair curl (°)', 'min strand growth time (s)',
        'max strand growth time (s)', 'division interval', 'max divisions per turn',
        'docks', 'max connection age (s)']
};

function fit(w) {
    const canvas = canvases[worlds.indexOf(w)];
    const size = w.params.world_size;
    const shift = (size - w.width) / 2;
    for (const c of w.cells) {
        c.x = Math.max(c.radius, Math.min(size - c.radius, c.x + shift));
        c.y = Math.max(c.radius, Math.min(size - c.radius, c.y + shift));
    }
    w.width = w.height = canvas.width = canvas.height = size;
    if (w.grows) {
        w.pixels = new Int32Array(size * size);
    }
}

function draw(i) {
    const w = worlds[i];
    const ctx = canvases[i].getContext('2d');
    ctx.fillStyle = '#000';
    ctx.fillRect(0, 0, w.width, w.height);
    w.drawLinks?.(ctx);
    for (const c of w.cells) {
        drawDisc(ctx, c.x, c.y, w.params['render size'] ?? c.radius, c.color);
    }
    w.drawOverlay?.(ctx);
}

function sliders(w, seed, base, extra = [], secondPreset) {
    const specs = parameterSpecs(w, base, extra);
    const i = worlds.indexOf(w);
    const panel = document.createElement('div');
    const controls = new Map();
    const p = w.params = {};
    const id = canvases[i].getAttribute('aria-labelledby');
    const peerId = id === 'interior-division' ? 'interior-strain'
        : id === 'interior-strain' ? 'interior-division' : null;
    function refresh() {
        for (const [name, [input, output]] of controls) {
            if (input.type === 'checkbox') {
                input.checked = p[name];
                continue;
            }
            input.value = name === 'world_size' ? sizes.indexOf(p[name]) : p[name];
            if (output) {
                output.value = p[name];
            }
            if (name === 'world_size') {
                input.setAttribute('aria-valuetext', p[name]);
            }
        }
        syncPhysics(w);
        w.showControls?.(controls);
        draw(i);
    }
    function setParam(name, value) {
        const previous = p[name];
        p[name] = value;
        w.changeParam?.(name, previous);
        if (name === 'world_size') {
            fit(w);
        }
        if (!w.resetCells && (name === 'cell count' || name === 'cell size')) {
            populate(w);
        }
        refresh();
    }
    for (const [name, initial, min, max, step] of specs) {
        if ((name === 'cell count' && w.fixedCount) ||
            (id === 'dividing-string' && name === 'division direction')) {
            continue;
        }
        const label = document.createElement('label');
        const input = document.createElement('input');
        const caption = name === 'cell count' ? (w.countLabel ?? name)
            : name === 'hair strands' ? 'strands'
            : name === 'hair curl (°)' ? 'strand curl (°)'
            : name === 'unconnected cell gap (× mean radius)' ? 'unconnected gap' : name;
        label.append(caption[0].toUpperCase() + caption.slice(1), input);
        if (typeof initial === 'string') {
            input.type = 'color';
            input.oninput = () => setParam(name, input.value);
            controls.set(name, [input]);
            continue;
        }
        if (typeof initial === 'boolean') {
            input.type = 'checkbox';
            input.oninput = () => {
                p[name] = input.checked;
                w.onToggle?.(name);
                draw(i);
            };
            controls.set(name, [input]);
            continue;
        }
        const output = document.createElement('output');
        Object.assign(input, {type: 'range', min, max, step});
        label.append(output);
        controls.set(name, [input, output]);
        if (id === 'dock-string-behaviour' && name === 'angular acceleration') {
            const advance = w.advance;
            const stepsPerChange = Math.round(2 / dt);
            w.advance = () => {
                const stepIndex = Math.round(w.time / dt);
                if (stepIndex > 0 && stepIndex % stepsPerChange === 0) {
                    input.value = (3000 * random(w) - 1500).toFixed(1);
                    p[name] = input.valueAsNumber;
                    output.value = input.value;
                }
                advance();
            };
            const useManualValue = () => { w.advance = advance; };
            input.addEventListener('pointerdown', useManualValue);
            input.addEventListener('input', useManualValue);
        }
        input.oninput = () => {
            const value = name === 'world_size' ? sizes[input.valueAsNumber] : input.valueAsNumber;
            setParam(name, value);
            if (peerId && name !== 'strain threshold') {
                divisionPanels.get(peerId).setParam(name, value);
            }
        };
    }
    const restart = document.createElement('button');
    restart.textContent = 'Restart';
    restart.onclick = () => {
        resetSystem(w, seed);
        canvases[i].width = canvases[i].height = w.width;
        refresh();
    };
    function resetParams(overrides = {}) {
        for (const [name, initial] of specs) {
            p[name] = overrides[name] ?? initial;
        }
        restart.onclick();
    }
    const reset = document.createElement('button');
    reset.className = 'reset-params';
    reset.textContent = 'Reset params';
    reset.onclick = () => {
        resetParams();
        if (peerId) {
            const peer = divisionPanels.get(peerId);
            peer.resetParams({'strain threshold': peer.params['strain threshold']});
        }
    };
    const buttons = document.createElement('span');
    buttons.className = 'actions';
    const extraParams = document.createElement('div');
    extraParams.id = id + '-extra';
    extraParams.hidden = true;
    const toggle = document.createElement('button');
    toggle.textContent = 'All';
    toggle.setAttribute('aria-controls', extraParams.id);
    toggle.setAttribute('aria-expanded', 'false');
    toggle.onclick = () => {
        extraParams.hidden = !extraParams.hidden;
        toggle.setAttribute('aria-expanded', String(!extraParams.hidden));
        toggle.textContent = extraParams.hidden ? 'All' : 'show less';
    };
    buttons.append(restart, reset, toggle);
    if (secondPreset) {
        const second = document.createElement('button');
        second.textContent = 'Reset params 2';
        second.onclick = () => resetParams(secondPreset);
        buttons.append(second);
    }
    const main = w.mainParams ?? mainParams[id];
    for (const name of main) {
        panel.append(controls.get(name)[0].parentElement);
    }
    for (const [name, [input]] of controls) {
        if (!main.includes(name)) {
            extraParams.append(input.parentElement);
        }
    }
    if (id === 'grow-hair') {
        const randomize = document.createElement('button');
        randomize.textContent = 'Randomize colours';
        randomize.onclick = () => {
            let hue = Math.random() * 360;
            const ctx = canvases[i].getContext('2d');
            const palette = Object.values(typeColours);
            for (const [name] of palette) {
                ctx.fillStyle = `hsl(${hue} 75% ${55 + Math.random() * 15}%)`;
                setParam(name, ctx.fillStyle);
                hue += 360 / palette.length;
            }
        };
        extraParams.querySelector('input[type=color]').parentElement.before(randomize);
    }
    panel.append(buttons, extraParams);
    canvases[i].after(panel);
    resetParams();
    if (peerId) {
        divisionPanels.set(id, {setParam, resetParams, params: p});
    }
}

let active = -1;
let preferred = -1;
let previous = 0;
let elapsed = 0;
function select() {
    const heights = canvases.map(canvas => {
        const r = canvas.getBoundingClientRect();
        return Math.min(innerHeight, r.bottom) - Math.max(0, r.top);
    });
    const most = Math.max(...heights);
    let next = most > 0 ? heights.indexOf(most) : -1;
    if (heights[preferred] > 0) {
        next = preferred;
    } else {
        preferred = -1;
    }
    if (next !== active) {
        active = next;
        elapsed = 0;
        previous = 0;
    }
}
const visibility = new IntersectionObserver(select, {threshold: [0, 0.25, 0.5, 0.75, 1]});
canvases.forEach((canvas, i) => {
    visibility.observe(canvas);
    const section = canvas.parentElement;
    function prefer() {
        preferred = i;
        select();
    }
    section.onpointermove = section.onpointerdown = prefer;
    section.addEventListener('focusin', prefer);
});
window.addEventListener('scroll', () => {
    preferred = -1;
    select();
}, {passive: true});
window.addEventListener('resize', select);
select();

function frame(now) {
    if (active >= 0 && worlds[active].grows) {
        const w = worlds[active], deadline = performance.now() + 10;
        while (w.phase < w.params.stepsPerFrame && performance.now() < deadline) {
            w.advance();
            w.phase++;
        }
        if (w.phase >= w.params.stepsPerFrame) {
            w.phase = 0;
            w.sketchFrame++;
            step(w);
            draw(active);
        }
    } else if (active >= 0 && previous) {
        elapsed += Math.min((now - previous) / 1000, 0.05);
        while (elapsed >= dt) {
            step(worlds[active]);
            elapsed -= dt;
        }
        draw(active);
    }
    previous = now;
    requestAnimationFrame(frame);
}
requestAnimationFrame(frame);

function startGrowthDemos() {
    for (const canvas of document.querySelectorAll('canvas[data-grid]')) {
        const stage = canvas.dataset.grid;
        canvas.width = canvas.height = 256;
        const ctx = canvas.getContext('2d');
        ctx.fillStyle = '#000';
        ctx.fillRect(0, 0, 256, 256);
        const spacing = 88;
        const cells = Array.from({length: 9}, (_, i) => [128 + spacing * (i % 3 - 1),
            128 + spacing * (Math.floor(i / 3) - 1), 16]);
        if (stage === 'divided' || stage === 'joined') {
            cells.push([128 + spacing / 2, 128, 12]);
        }
        const docks = cells.map(() => [false, false, false, false]);
        function bond(a, b, direction, added = false) {
            docks[a][direction] = docks[b][direction + 2] = true;
            ctx.strokeStyle = added ? '#f00' : '#944';
            ctx.lineWidth = added ? 3 : 1.5;
            ctx.beginPath();
            ctx.moveTo(cells[a][0], cells[a][1]);
            ctx.lineTo(cells[b][0], cells[b][1]);
            ctx.stroke();
        }
        for (let i = 0; i < 9; i++) {
            if (i % 3 < 2 && (i !== 4 || stage === 'intact' || stage === 'selected')) {
                bond(i, i + 1, 0);
            }
            if (i < 6) {
                bond(i, i + 3, 1);
            }
        }
        if (stage === 'joined') {
            bond(4, 9, 0, true);
            bond(9, 5, 0, true);
        }
        ctx.lineWidth = 1.5;
        for (const [i, [x, y, r]] of cells.entries()) {
            drawDisc(ctx, x, y, r, i === 4 && stage !== 'intact' ? '#f00' : '#fff');
            for (const [d, connected] of docks[i].entries()) {
                const angle = d * Math.PI / 2;
                drawDock(ctx, x + r * Math.cos(angle), y + r * Math.sin(angle),
                    angle, r, connected);
            }
        }
    }
    for (const [i, canvas] of canvases.entries()) {
        const w = worlds[i];
        const mode = canvas.getAttribute('aria-labelledby');
        sliders(w, ...setupSystem(w, mode));
        if (!w.resetCells) {
            continue;
        }
        canvas.style.touchAction = 'pan-y';
        canvas.onpointerdown = event => {
            const rect = canvas.getBoundingClientRect();
            const x = (event.clientX - rect.left) * w.width / rect.width;
            const y = (event.clientY - rect.top) * w.height / rect.height;
            const c = w.cells.find(c => Math.hypot(c.x - x, c.y - y) < c.radius + 4);
            if (!c) {
                return;
            }
            canvas.setPointerCapture(event.pointerId);
            w.dragging = c;
            c.invMass = c.invInertia = c.vx = c.vy = c.spin = 0;
        };
        canvas.onpointermove = event => {
            if (w.dragging) {
                const rect = canvas.getBoundingClientRect();
                w.dragging.x = (event.clientX - rect.left) * w.width / rect.width;
                w.dragging.y = (event.clientY - rect.top) * w.height / rect.height;
            }
        };
        canvas.onlostpointercapture = () => { w.dragging = null; };
    }
}
