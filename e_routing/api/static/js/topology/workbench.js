/**
 * Topology Workbench
 *
 * Responsibilities:
 * - Single, Compare and Difference visualization modes.
 * - Topology filtering.
 * - Network telemetry.
 * - Edge audit table.
 * - Synchronization with the existing graph renderer.
 *
 * Public interface:
 * - window.stitchRefreshTopology()
 *
 * Existing topology state and graph ownership remain unchanged.
 */

(function () {
    let mode = 'single';
    let filter = 'all';
    let auditFilter = 'all';

    const $ = id => document.getElementById(id);

    const num = value => typeof value === 'number' && Number.isFinite(value) ? value : null;

    function links() {
        return window.stitchGetTopologyLinks?.() || [];
    }


    function renderDifferenceLabels(svg, baselineById, currentById) {
        if (mode !== 'difference') return;

        const showDeltas = document.body.classList.contains('studio-show-deltas');

        const criticalIds = new Set((window.stitchTopologyCritical || [])
            .map(String));

        const matrix = svg.getScreenCTM();

        if (!matrix) return;

        const scale = Math.hypot(matrix.a, matrix.b);

        if (!Number.isFinite(scale) || scale <= 0) return;

        const viewport = svg.getBoundingClientRect();

        const obstacles = [document.getElementById('stitch-inspector-stack'), document.querySelector('.topology-toolbar')]
            .filter(Boolean)
            .map(element => element.getBoundingClientRect())
            .filter(rect => rect.width > 0 && rect.height > 0);

        const occupied = [...obstacles,

            ...Array.from(svg.querySelectorAll('[data-vertex-id]'), node => node.getBoundingClientRect())];

        function overlaps(a, b, gap = 4) {
            return (a.left < b.right + gap && a.right > b.left - gap && a.top < b.bottom + gap && a.bottom > b.top - gap);
        }

        function insideViewport(rect) {
            return (rect.left >= Math.max(viewport.left, 0) && rect.right <= Math.min(viewport.right, window.innerWidth) && rect.top >= Math.max(viewport.top, 0) && rect.bottom <= Math.min(viewport.bottom, window.innerHeight));
        }

        const candidates = [];

        for (const line of svg.querySelectorAll('line[data-edge-id], line[data-failed-edge-id]')) {
            if (line.classList.contains('stitch-filtered-out')) {
                continue;
            }

            const id = line.dataset.edgeId ?? line.dataset.failedEdgeId;

            const failed = line.classList.contains('stitch-delta-failed');

            const critical = failed && criticalIds.has(id);

            const raw = line.dataset.relativeDelta;

            const delta = raw == null || raw === '' ? null : Number(raw);

            // Critical disconnections remain visible even
            // when ordinary delta annotations are disabled.
            if (!showDeltas && !critical) continue;

            if (!failed && (!Number.isFinite(delta) || Math.abs(delta) <= 1)) {
                continue;
            }

            candidates.push({
                line, id, failed, critical, delta
            });
        }

        candidates.sort((a, b) => Number(b.critical) - Number(a.critical) || Number(b.failed) - Number(a.failed) || Math.abs(b.delta ?? 0) - Math.abs(a.delta ?? 0));

        let rendered = 0;

        for (const item of candidates) {
            if (rendered >= 40) break;
            const {
                line, id, failed, critical, delta
            } = item;

            const x = (Number(line.getAttribute('x1')) + Number(line.getAttribute('x2'))) / 2;

            const y = (Number(line.getAttribute('y1')) + Number(line.getAttribute('y2'))) / 2;

            const before = baselineById.get(id);
            const after = currentById.get(id);

            const capacityDelta = telemetryPercent(telemetryNumber(before?.capacity), telemetryNumber(after?.capacity));

            const capacityChanged = !failed && Number.isFinite(capacityDelta) && Math.abs(capacityDelta) > 1e-9;

            let headline;
            let configuration;
            let color;

            if (critical) {
                headline = 'Disconnected';
                configuration = 'Link removed';
                color = '#991b1b';

            } else if (failed) {
                headline = 'Failed link';
                configuration = 'Link removed';
                color = '#47464a';

            } else {
                headline = `Δ ${telemetryPercentText(delta)}`;

                configuration = capacityChanged ? `Capacity ${telemetryPercentText(capacityDelta)}` : null;

                color = delta < 0 ? '#005236' : '#991b1b';
            }

            // Compact dimensions based on actual text length.

            // Dimensions are now expressed in screen pixels.
            const width = Math.max(76, headline.length * 7 + 12, (configuration?.length || 0) * 6.5 + 12);

            const height = configuration ? 32 : 20;

            const anchor = svg.createSVGPoint();

            anchor.x = x;
            anchor.y = y;

            const screen = anchor.matrixTransform(matrix);

            // Try above, below, right and left of the edge.
            const offsets = [[-width / 2, -height - 6], [-width / 2, 6], [8, -height / 2], [-width - 8, -height / 2]];

            const placements = offsets.map(([dx, dy]) => ({
                dx, dy, rect: {
                    left: screen.x + dx, right: screen.x + dx + width,

                    top: screen.y + dy, bottom: screen.y + dy + height
                }
            }));

            let placement = placements.find(item => insideViewport(item.rect) && !occupied.some(rect => overlaps(item.rect, rect)));

            // Critical disconnections have priority.
            // Allow node overlap if no ordinary position fits,
            // but never position behind the inspector.
            if (!placement && critical) {
                placement = placements.find(item => insideViewport(item.rect) && !obstacles.some(rect => overlaps(item.rect, rect)));
            }

            if (!placement) continue;

            occupied.push(placement.rect);

            const group = svgEl('g', {
                class: critical ? 'stitch-delta-label studio-critical-label' : 'stitch-delta-label',

                transform: `translate(${x}, ${y}) ` + `scale(${1 / scale}) ` + `translate(${placement.dx}, ${placement.dy})`
            });

            group.dataset.annotationEdgeId = id;

            const background = svgEl('rect', {
                x: 0, y: 0, width, height, rx: 1,

                fill: '#ffffff', stroke: critical ? '#991b1b' : '#c8c5ca',

                'stroke-width': 0.8
            });

            const value = svgEl('text', {
                x: width / 2, y: 14,

                'text-anchor': 'middle',

                class: 'studio-delta-value', fill: color
            });

            value.textContent = headline;

            group.append(background, value);

            if (configuration) {
                const detail = svgEl('text', {
                    x: width / 2, y: 26,

                    'text-anchor': 'middle',

                    class: 'studio-delta-detail'
                });

                detail.textContent = configuration;

                group.appendChild(detail);
            }

            svg.appendChild(group);

            rendered++;

        }
    }


    function paintMode(svg, all) {
        if (!document.body.classList.contains('topology-view')) return;

        document.body.classList.toggle('stitch-mode-compare', mode === 'compare');

        document.body.classList.toggle('stitch-mode-difference', mode === 'difference');

        const baseline = window.stitchTopologyBaseline || [];

        const baselineById = new Map(baseline.map(l => [String(l.edge_id), l]));

        const currentById = new Map((window.stitchTopologyCurrent || all)
            .map(l => [String(l.edge_id), l]));

        const failed = new Set((window.stitchTopologyFailed || []).map(String));

        const baselineSvg = $('stitch-baseline-graph');

        baselineSvg.replaceChildren();

        baselineSvg.setAttribute('viewBox', svg.getAttribute('viewBox') || '0 0 720 340');

        if (mode === 'compare') {
            // Clone exact geometry, labels, and vertices from
            // the live graph; then restyle baseline edges using
            // baseline measurements, not scenario values.

            for (const child of svg.children) {
                if (child.classList?.contains('stitch-commodity-overlay') || child.classList?.contains('stitch-delta-label')) continue;

                const clone = child.cloneNode(true);

                if (clone.tagName.toLowerCase() === 'line') {
                    const id = clone.dataset.edgeId || clone.dataset.failedEdgeId;

                    if (!baselineById.has(String(id))) continue;

                    const baselineEdge = baselineById.get(String(id));

// Highlight configured edges without applying
// scenario utilization colors to the baseline.
                    const capacityModified = child.dataset.capacityModified === 'true';

                    styleTopologyEdge(clone, baselineEdge, {
                        failed: false, modified: capacityModified
                    });

// Remove differential styling inherited from
// the previously displayed visualization mode.
                    for (const className of [...clone.classList]) {
                        if (className.startsWith('stitch-delta-')) {
                            clone.classList.remove(className);
                        }
                    }

                    delete clone.dataset.relativeDelta;

                    clone.style.removeProperty('--studio-delta-width');

                    clone.querySelector('title[data-stitch-difference]')?.remove();

                    clone.dataset.edgeId = String(id);
                    delete clone.dataset.failedEdgeId;

                    clone.style.opacity = '1';

                    clone.classList.remove('selected-edge');

                    clone.classList.toggle('topology-multi-selected', (window.stitchGetSelectedIds?.() || [])
                        .some(selectedId => String(selectedId) === String(id)));

                    clone.classList.toggle('stitch-filtered-out', child.classList.contains('stitch-filtered-out'));
                }

                baselineSvg.append(clone);
            }
        }

        svg.querySelectorAll('.stitch-delta-label')
            .forEach(el => el.remove());


        svg.querySelectorAll('line').forEach(line => {
            const classes = ['stitch-delta-improved', 'stitch-delta-worsened', 'stitch-delta-strong-improvement', 'stitch-delta-improvement', 'stitch-delta-neutral', 'stitch-delta-slight-worsening', 'stitch-delta-strong-worsening', 'stitch-delta-failed', 'stitch-delta-unavailable'];

            line.classList.remove(...classes);

            line.querySelector('title[data-stitch-difference]')?.remove();

            delete line.dataset.relativeDelta;

            line.style.removeProperty('--studio-delta-width');

            if (mode !== 'difference' && mode !== 'compare') {
                return;
            }

            const id = String(line.dataset.edgeId || line.dataset.failedEdgeId || '');

            if (!id) return;

            const baselineEdge = baselineById.get(id);
            const currentEdge = currentById.get(id);

            const before = num(baselineEdge?.utilization);
            const after = num(currentEdge?.utilization);

            let classification = 'stitch-delta-unavailable';
            let description = 'Comparison unavailable';

            if (failed.has(id)) {
                classification = 'stitch-delta-failed';

                description = 'Physical link removed from scenario';

            } else if (!baselineEdge || !currentEdge || currentEdge.topology_unmeasured || before === null || after === null || before < 0 || after < 0) {
                description = 'Baseline or current measurement unavailable';

            } else if (before === 0 && after === 0) {
                classification = 'stitch-delta-neutral';

                description = 'Both baseline and current utilization are zero';

            } else if (before === 0) {
                description = `Utilization increased from zero to ` + `${after.toFixed(3)}; relative change undefined`;

            } else {
                const delta = 100 * (after - before) / before;

                if (delta <= -20) {
                    classification = 'stitch-delta-strong-improvement';

                } else if (delta < -1) {
                    classification = 'stitch-delta-improvement';

                } else if (delta <= 1) {
                    classification = 'stitch-delta-neutral';

                } else if (delta <= 20) {
                    classification = 'stitch-delta-slight-worsening';

                } else {
                    classification = 'stitch-delta-strong-worsening';
                }

                line.dataset.relativeDelta = String(delta);

                const magnitude = Math.min(Math.abs(delta) / 100, 1);

                const width = 1.4 + 2.1 * magnitude;

                line.style.setProperty('--studio-delta-width', `${width}px`);

                description = `${delta >= 0 ? '+' : ''}${delta.toFixed(2)}%` + ` utilization change` + ` (${before.toFixed(3)} → ${after.toFixed(3)})`;
            }

            line.classList.add(classification);

            const title = document.createElementNS('http://www.w3.org/2000/svg', 'title');

            title.dataset.stitchDifference = 'true';
            title.textContent = description;

            line.appendChild(title);
        });

        scheduleGraphPresentation();

        $('graph-delta-toggle').disabled = mode !== 'difference';

        $('stitch-topology-canvas-legend').textContent = mode === 'difference' ? 'GREEN: IMPROVED · RED: WORSENED · GRAY: UNCHANGED · DASHED: FAILED · DOTTED: Δ UNAVAILABLE' : mode === 'compare' ? 'LEFT: BASELINE · RIGHT: CURRENT SCENARIO' : '■ VERTICES · ━ PHYSICAL LINKS';

    }


    function telemetryNumber(value) {
        return Number.isFinite(value) && value >= 0 ? value : null;
    }


    function telemetryFormat(value, decimals = 3) {
        return Number.isFinite(value) ? value.toFixed(decimals) : 'N/A';
    }


    function telemetrySigned(value, decimals = 3) {
        if (!Number.isFinite(value)) return 'N/A';

        const normalized = Math.abs(value) < 1e-9 ? 0 : value;

        return `${normalized > 0 ? '+' : ''}` + normalized.toFixed(decimals);
    }


    function telemetryPercent(before, after) {
        if (!Number.isFinite(before) || !Number.isFinite(after) || before <= 0) {
            return null;
        }

        const delta = 100 * (after - before) / before;

        return Number.isFinite(delta) ? delta : null;
    }


    function telemetryPercentText(value) {
        return Number.isFinite(value) ? `${telemetrySigned(value, 2)}%` : 'N/A';
    }


    function telemetryNodeName(id) {
        return String(id);
    }


    function buildTopologyMeasurements(all) {
        const baseline = new Map((window.stitchTopologyBaseline || [])
            .map(link => [String(link.edge_id), link]));

        const current = new Map((window.stitchTopologyCurrent || [])
            .map(link => [String(link.edge_id), link]));

        const failedIds = new Set((window.stitchTopologyFailed || []).map(String));

        return all.map(link => {
            const id = String(link.edge_id);

            const before = baseline.get(id);
            const after = current.get(id);

            const failed = Boolean(link.topology_failed) || failedIds.has(id);

            const measured = !failed && Boolean(after) && !after.topology_unmeasured && !link.topology_unmeasured;

            const baselineUtilization = telemetryNumber(before?.utilization);

            const scenarioUtilization = measured ? telemetryNumber(after.utilization) : null;

            const baselineLoad = telemetryNumber(before?.load);

            const scenarioLoad = measured ? telemetryNumber(after.load) : null;

            const baselineCapacity = telemetryNumber(before?.capacity);

            const scenarioCapacity = failed ? null : telemetryNumber(after?.capacity);

            const utilizationDelta = telemetryPercent(baselineUtilization, scenarioUtilization);

            const capacityDelta = telemetryPercent(baselineCapacity, scenarioCapacity);

            const loadDelta = baselineLoad !== null && scenarioLoad !== null ? scenarioLoad - baselineLoad : null;

            let status = 'unavailable';

            if (failed) {
                status = 'failed';

            } else if (baselineUtilization === 0 && scenarioUtilization === 0) {
                status = 'unchanged';

            } else if (Number.isFinite(utilizationDelta)) {
                status = utilizationDelta < -1 ? 'relieved' : utilizationDelta > 1 ? 'worsened' : 'unchanged';
            }

            return {
                id, link, failed, status,

                sourceName: telemetryNodeName(link.source),

                targetName: telemetryNodeName(link.target),

                baselineUtilization, scenarioUtilization, utilizationDelta,

                baselineLoad, scenarioLoad, loadDelta,

                baselineCapacity, scenarioCapacity, capacityDelta
            };
        });
    }


    function renderRequestedNetworkSummary(rows) {
        const surviving = rows.filter(row => !row.failed);

        const baselineComplete = rows.length > 0 && rows.every(row => row.baselineUtilization !== null);

        const scenarioComplete = surviving.length > 0 && surviving.every(row => row.scenarioUtilization !== null);


        // 1. Maximum bottleneck utilization

        const baselineMax = baselineComplete ? rows.reduce((max, row) => Math.max(max, row.baselineUtilization), 0) : null;

        const scenarioMax = scenarioComplete ? surviving.reduce((max, row) => Math.max(max, row.scenarioUtilization), 0) : null;

        $('stitch-stat-max').textContent = scenarioMax === null ? 'N/A' : `${telemetryFormat(scenarioMax)}×`;

        $('stitch-stat-max-delta').textContent = baselineMax !== null && scenarioMax !== null ? `${telemetryFormat(baselineMax)} → ` + `${telemetryFormat(scenarioMax)} · ` + telemetryPercentText(telemetryPercent(baselineMax, scenarioMax)) : 'N/A vs baseline';


        // 2. Worst edge change
        // 3. Best improved edge

        let best = null;
        let worst = null;

        for (const row of rows) {
            if (row.status === 'relieved' && (!best || row.utilizationDelta < best.utilizationDelta)) {
                best = row;
            }

            if (row.status === 'worsened' && (!worst || row.utilizationDelta > worst.utilizationDelta)) {
                worst = row;
            }
        }

        function renderExtreme(prefix, row, emptyMessage) {
            $(prefix).textContent = row ? telemetryPercentText(row.utilizationDelta) : emptyMessage;

            $(prefix + '-endpoints').textContent = row ? `Edge ${row.id} · ` + `${row.sourceName} ↔ ${row.targetName}` : '—';

            $(prefix + '-values').textContent = row ? `${telemetryFormat(row.baselineUtilization)}` + ` → ${telemetryFormat(row.scenarioUtilization)}` : '—';
        }

        const comparable = rows.some(row => row.status === 'relieved' || row.status === 'worsened' || row.status === 'unchanged');

        renderExtreme('stitch-stat-worst', worst, comparable ? 'No measured regression' : 'N/A');

        renderExtreme('stitch-stat-best', best, comparable ? 'No measured improvement' : 'N/A');


// 4. Average edge utilization

        const baselineAverage = baselineComplete ? rows.reduce((sum, row) => sum + row.baselineUtilization, 0) / rows.length : null;

        const scenarioAverage = scenarioComplete ? surviving.reduce((sum, row) => sum + row.scenarioUtilization, 0) / surviving.length : null;

        $('stitch-stat-avg').textContent = scenarioAverage === null ? 'N/A' : `${telemetryFormat(scenarioAverage)}×`;

        $('stitch-stat-avg-delta').textContent = baselineAverage !== null && scenarioAverage !== null ? `${telemetryFormat(baselineAverage)} → ` + `${telemetryFormat(scenarioAverage)} · ` + telemetryPercentText(telemetryPercent(baselineAverage, scenarioAverage)) : 'N/A vs baseline';


        // 5. Latency difference

        $('stitch-stat-latency').textContent = 'Not measured';

        $('stitch-stat-latency-delta').textContent = 'N/A vs baseline';


        // 6. Net capacity upgrade

        const capacityComplete = surviving.length > 0 && surviving.every(row => row.baselineCapacity !== null && row.scenarioCapacity !== null);

        if (!capacityComplete) {
            $('stitch-stat-capacity').textContent = 'N/A';
            $('stitch-stat-capacity-detail').textContent = '—';
            return;
        }

        const baselineCapacity = surviving.reduce((sum, row) => sum + row.baselineCapacity, 0);

        const scenarioCapacity = surviving.reduce((sum, row) => sum + row.scenarioCapacity, 0);

        const absoluteUpgrade = scenarioCapacity - baselineCapacity;

        const relativeUpgrade = telemetryPercent(baselineCapacity, scenarioCapacity);

        $('stitch-stat-capacity').textContent = telemetryPercentText(relativeUpgrade);

        $('stitch-stat-capacity-detail').textContent = `${telemetrySigned(absoluteUpgrade)} capacity units`;
    }


    function renderRequestedTelemetryTable(rows, svg) {
        const body = $('stitch-audit-rows');

        body.replaceChildren();

        const matching = rows.filter(row => auditFilter === 'all' || row.status === auditFilter);

        const visible = matching.slice(0, 1000);

        $('studio-audit-count').textContent = `${visible.length} / ${matching.length} edges`;

        const fragment = document.createDocumentFragment();

        const statusLabels = {
            relieved: 'Relieved',
            worsened: 'Worsened',
            unchanged: 'Unchanged',
            failed: 'Failed',
            unavailable: 'Unavailable'
        };

        for (const row of visible) {
            const tr = document.createElement('tr');

            tr.dataset.edgeId = row.id;
            tr.dataset.status = row.status;

            // Capacity and applied capacity modification.
            let capacity = telemetryFormat(row.scenarioCapacity);

            if (Number.isFinite(row.capacityDelta) && Math.abs(row.capacityDelta) > 1e-9) {
                capacity += ` (${telemetryPercentText(row.capacityDelta)})`;
            }

            const values = [row.id, row.sourceName, row.targetName,

                telemetryFormat(row.baselineLoad), telemetryFormat(row.scenarioLoad), telemetrySigned(row.loadDelta),

                'N/A',

                row.failed ? 'Removed' : capacity,

                statusLabels[row.status]];

            values.forEach(value => {
                const td = document.createElement('td');

                td.textContent = String(value ?? 'N/A');

                tr.appendChild(td);
            });

            // Preserve the existing edge selection behavior.
            tr.addEventListener('click', () => {
                const id = CSS.escape(row.id);

                svg.querySelector(`line[data-edge-id="${id}"],` + `line[data-failed-edge-id="${id}"]`)?.dispatchEvent(new MouseEvent('click', {
                    bubbles: true
                }));
            });

            fragment.appendChild(tr);
        }

        if (!visible.length) {
            const tr = document.createElement('tr');

            tr.className = 'studio-audit-empty';

            const td = document.createElement('td');

            td.colSpan = 9;

            td.textContent = rows.length ? 'No matching edges.' : 'Run a scenario to obtain edge measurements.';

            tr.appendChild(td);
            fragment.appendChild(tr);
        }

        body.appendChild(fragment);
    }

    function update() {
        const all = links(), svg = $('graph');

        if (!svg) return;

        const vertices = new Set();

        all.forEach(l => {
            vertices.add(l.source);
            vertices.add(l.target);
        });

        $('stitch-topology-count').textContent = `${vertices.size} NODES · ${all.length} EDGES`;

        const measurements = buildTopologyMeasurements(all);

        renderRequestedNetworkSummary(measurements);

        $('stitch-topology-state').textContent = mode === 'single' ? 'STATE: CURRENT TOPOLOGY' : mode === 'compare' ? 'STATE: BASELINE VS CURRENT' : 'STATE: DIFFERENTIAL Δ';

        $('stitch-topology-canvas-label').textContent = mode === 'single' ? 'VIEW: SINGLE TOPOLOGY' : mode === 'compare' ? 'VIEW: BASELINE / CURRENT' : 'VIEW: DIFFERENCE Δ (CURRENT − BASELINE)';

        const byId = new Map(all.map(l => [String(l.edge_id), l]));

        svg.querySelectorAll('line').forEach(line => {
            const id = line.dataset.edgeId || line.dataset.failedEdgeId;

            if (!id) return;

            const l = byId.get(id);

            if (!l) return;

            const util = num(l.utilization);

            const selected = (window.stitchGetSelectedIds?.() || [])
                .map(String).includes(id);

            const visible = filter === 'all' || (filter === 'congested' && util !== null && util > 1) || (filter === 'modified' && (l.topology_failed || line.dataset.capacityModified === 'true')) || (filter === 'selected' && selected);

            line.classList.toggle('stitch-filtered-out', !visible);
        });

        paintMode(svg, all);

        renderRequestedTelemetryTable(measurements, svg);
    }

    window.stitchRefreshDifferenceLabels = function () {
        const svg = $('graph');

        if (!svg) return;

        svg.querySelectorAll('.stitch-delta-label')
            .forEach(element => element.remove());

        if (mode !== 'difference' || !document.body.classList.contains('topology-view')) {
            return;
        }

        const baselineById = new Map((window.stitchTopologyBaseline || [])
            .map(link => [String(link.edge_id), link]));

        const currentById = new Map((window.stitchTopologyCurrent || [])
            .map(link => [String(link.edge_id), link]));

        renderDifferenceLabels(svg, baselineById, currentById);
    };

    // Preserve the existing public refresh interface.
    window.stitchRefreshTopology = update;

    document.addEventListener('DOMContentLoaded', () => {
        if (!document.body.classList.contains('topology-view')) {
            const g = $('graph');
            const wrap = document.querySelector('.graph-panel .graph-wrap');

            if (g && wrap && g.parentElement !== wrap) {
                wrap.appendChild(g);
            }
        }

        document.querySelectorAll('#stitch-topology-ribbon [data-mode]').forEach(b => b.addEventListener('click', () => {
            mode = b.dataset.mode;

            document.querySelectorAll('#stitch-topology-ribbon [data-mode]').forEach(x => x.classList.toggle('active', x === b));

            update();
        }));

        $('stitch-topology-filter')?.addEventListener('change', e => {
            filter = e.target.value;
            update();
        });

        $('stitch-topology-rerun')?.addEventListener('click', () => $('nav-analysis')?.click());

        $('stitch-telemetry-toggle')?.addEventListener('click', () => {
            const el = $('stitch-telemetry-body');

            el.hidden = !el.hidden;
            el.style.display = el.hidden ? 'none' : 'grid';
        });

        $('stitch-audit-toggle')?.addEventListener('click', () => {
            const el = $('stitch-topology-audit');

            el.classList.toggle('expanded');

            $('stitch-audit-toggle').textContent = el.classList.contains('expanded') ? 'COLLAPSE DETAILS' : 'EXPAND DETAILS';
        });

        $('stitch-topology-audit-header')?.addEventListener('click', e => {
            if (e.target.id !== 'stitch-audit-toggle') {
                $('stitch-audit-toggle').click();
            }
        });

        function toggleAnnotations(buttonId, bodyClass) {
            const button = $(buttonId);

            const enabled = document.body.classList.toggle(bodyClass);

            button.setAttribute('aria-pressed', String(enabled));
        }

        $('graph-node-label-toggle').addEventListener('click', () => {
            toggleAnnotations('graph-node-label-toggle', 'studio-show-node-labels');
        });

        $('graph-delta-toggle').addEventListener('click', () => {
            toggleAnnotations('graph-delta-toggle', 'studio-show-deltas');

            update();
        });

        $('graph')?.addEventListener('click', () => requestAnimationFrame(update));

        document.querySelectorAll('[data-audit-filter]')
            .forEach(button => {

                button.addEventListener('click', () => {

                    auditFilter = button.dataset.auditFilter;

                    document.querySelectorAll('[data-audit-filter]').forEach(item => {

                        item.setAttribute('aria-pressed', String(item === button));

                    });

                    const svg = $('graph');

                    if (!svg) return;

                    renderRequestedTelemetryTable(buildTopologyMeasurements(links()), svg);

                });

            });
        update();
    });
})();
