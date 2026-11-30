function topologyLayout(links) {
    const vertices = [...new Set(links.flatMap(l => [l.source, l.target]))]
        .sort((a, b) => Number(a) - Number(b));
    const key = vertices.join(',') + '|' + links
        .map(l => `${Math.min(l.source, l.target)}:${Math.max(l.source, l.target)}`)
        .sort().join(',');
    if (layoutCache.key === key) return layoutCache.positions;
    const positions = new Map();
    if (!vertices.length) return positions;
    const adjacency = new Map(vertices.map(v => [v, new Set()]));
    for (const l of links) {
        adjacency.get(l.source)?.add(l.target);
        adjacency.get(l.target)?.add(l.source);
    }
    // Deterministic graph-distance layering: physically connected neighbors
    // determine placement, not vertex ID order around an ellipse.
    const seen = new Set();
    const components = [];
    for (const vertex of vertices) {
        if (seen.has(vertex)) continue;
        const component = [];
        const queue = [vertex];
        seen.add(vertex);
        for (let i = 0; i < queue.length; i++) {
            const v = queue[i];
            component.push(v);
            for (const neighbor of [...adjacency.get(v)].sort((a, b) => a - b)) {
                if (!seen.has(neighbor)) {
                    seen.add(neighbor);
                    queue.push(neighbor);
                }
            }
        }
        components.push(component);
    }
    components.sort((a, b) => b.length - a.length);
    let yOffset = 0;
    for (const component of components) {
        // A high-degree vertex is a useful deterministic BFS root.
        const root = [...component].sort((a, b) => adjacency.get(b).size - adjacency.get(a).size || a - b)[0];
        const layers = [];
        const depth = new Map([[root, 0]]);
        const queue = [root];
        for (let i = 0; i < queue.length; i++) {
            const v = queue[i], d = depth.get(v);
            (layers[d] ||= []).push(v);
            for (const u of [...adjacency.get(v)].sort((a, b) => a - b)) {
                if (!depth.has(u)) {
                    depth.set(u, d + 1);
                    queue.push(u);
                }
            }
        }
        const maxLayer = Math.max(1, layers.length - 1);
        for (let d = 0; d < layers.length; d++) {
            const layer = layers[d];
            for (let j = 0; j < layer.length; j++) {
                positions.set(layer[j], {
                    x: 48 + 624 * d / maxLayer, y: 26 + yOffset + 265 * (j + 1) / (layer.length + 1)
                });
            }
        }
        yOffset += components.length > 1 ? 290 : 0;
    }
    // Iterative neighbor attraction + short-range repulsion spreads clusters.
    // Cap quadratic repulsion work for very large imported networks.
    if (vertices.length <= 260 && components.length === 1) {
        for (let iteration = 0; iteration < 75; iteration++) {
            const forces = new Map(vertices.map(v => [v, {x: 0, y: 0}]));
            for (const l of links) {
                const a = positions.get(l.source), b = positions.get(l.target);
                if (!a || !b) continue;
                const dx = b.x - a.x, dy = b.y - a.y;
                const distance = Math.max(1, Math.hypot(dx, dy));
                const strength = (distance - 65) * .007;
                const fx = dx / distance * strength, fy = dy / distance * strength;
                forces.get(l.source).x += fx;
                forces.get(l.source).y += fy;
                forces.get(l.target).x -= fx;
                forces.get(l.target).y -= fy;
            }
            for (let i = 0; i < vertices.length; i++) for (let j = i + 1; j < vertices.length; j++) {
                const a = positions.get(vertices[i]), b = positions.get(vertices[j]);
                const dx = a.x - b.x, dy = a.y - b.y, dist2 = Math.max(16, dx * dx + dy * dy);
                if (dist2 > 130 * 130) continue;
                const magnitude = 180 / dist2;
                const fx = dx * magnitude, fy = dy * magnitude;
                forces.get(vertices[i]).x += fx;
                forces.get(vertices[i]).y += fy;
                forces.get(vertices[j]).x -= fx;
                forces.get(vertices[j]).y -= fy;
            }
            for (const v of vertices) {
                const p = positions.get(v), f = forces.get(v);
                p.x = Math.max(18, Math.min(702, p.x + Math.max(-8, Math.min(8, f.x))));
                p.y = Math.max(16, Math.min(324, p.y + Math.max(-8, Math.min(8, f.y))));
            }
        }
    }
    // Fit complete layout, including disconnected components, into the canvas.
    const xs = [...positions.values()].map(p => p.x);
    const ys = [...positions.values()].map(p => p.y);
    const minX = Math.min(...xs), maxX = Math.max(...xs), minY = Math.min(...ys), maxY = Math.max(...ys);
    const scale = Math.min(660 / Math.max(1, maxX - minX), 280 / Math.max(1, maxY - minY));
    const offsetX = (720 - (maxX - minX) * scale) / 2, offsetY = (340 - (maxY - minY) * scale) / 2;
    for (const p of positions.values()) {
        p.x = offsetX + (p.x - minX) * scale;
        p.y = offsetY + (p.y - minY) * scale;
    }
    layoutCache = {key, positions};
    return positions;
}

function selectTopologyLinks(links) {
    const vertices = new Set(links.flatMap(l => [l.source, l.target]));
    return {
        large: vertices.size > LARGE_NETWORK_THRESHOLD || links.length > 150,
        visible: links,
        ranked: [...links].sort((a, b) => (Number(b.utilization) || 0) - (Number(a.utilization) || 0))
    };
}

function styleTopologyEdge(line, edge, {failed = false, modified = false} = {}) {
    const utilization = edge.utilization;

    const measured = Number.isFinite(utilization) && utilization >= 0;

    const utilizationColor = !measured ? '#c8c5ca' : utilization > 2 ? '#ba1a1a' : utilization > 1 ? '#c58a25' : '#8d959b';

    const neutralColor = failed || modified ? '#47464a' : '#c8c5ca';

    line.classList.add('studio-physical-edge');

    line.dataset.capacityModified = String(modified);
    line.dataset.failed = String(failed);

    line.style.setProperty('--studio-utilization-color', failed ? '#47464a' : utilizationColor);

    line.style.stroke = `var(--studio-edge-paint, ${neutralColor})`;

    line.style.strokeWidth = failed || modified ? '2.4' : '1.3';

    line.style.strokeOpacity = '1';

    line.style.strokeDasharray = failed ? '6 4' : 'none';

    line.style.vectorEffect = 'non-scaling-stroke';
}

function topologyReferenceOnlyLinks(links, failedEdgeId) {
    return links
        .filter(link => link.edge_id !== failedEdgeId)
        .map(link => ({
            ...link, utilization: NaN, load: null, topology_unmeasured: true
        }));
}

/**
 * Deterministic color for a directed commodity pair.
 */
function topologyCommodityColor(source, target) {
    const key = `${source}:${target}`;

    let hash = 2166136261;

    for (const char of key) {
        hash = Math.imul(
            hash ^ char.charCodeAt(0),
            16777619
        );
    }

    const hue = (hash >>> 0) % 360;

    return `hsl(${hue}, 65%, 45%)`;
}


/**
 * Index explicitly modified commodities by vertex.
 */
function topologyCommodityEndpoints(workspace) {
    const endpoints = new Map();

    const overrides =
        workspace?.commodity_overrides || [];

    for (const override of overrides) {
        const source = Number(override.source);
        const target = Number(override.target);
        const factor = Number(override.factor);

        if (
            !Number.isSafeInteger(source) ||
            !Number.isSafeInteger(target) ||
            source < 0 ||
            target < 0 ||
            source === target ||
            !Number.isFinite(factor) ||
            factor <= 0 ||
            factor === 1
        ) {
            continue;
        }

        const commodity = {
            source,
            target,
            factor,
            color: topologyCommodityColor(source, target)
        };

        for (const vertex of [source, target]) {
            if (!endpoints.has(vertex)) {
                endpoints.set(vertex, []);
            }

            endpoints.get(vertex).push(commodity);
        }
    }

    return endpoints;
}

/**
 * Limit square dimensions according to local
 * vertex spacing.
 *
 * Calculated once per graph rendering.
 */
function topologyNodeSizeLimits(positions, nominalSize) {
    const entries = [...positions.entries()]
        .sort((a, b) => a[1].x - b[1].x);

    const limits = new Map();

    const separation = 0.65;
    const searchDistance = nominalSize / separation;

    for (let i = 0; i < entries.length; i++) {
        const [id, point] = entries[i];

        let nearest = Infinity;

        for (const direction of [-1, 1]) {
            for (let j = i + direction; j >= 0 && j < entries.length; j += direction) {
                const other = entries[j][1];

                const dx = Math.abs(point.x - other.x);

                if (dx > searchDistance) break;

                const dy = Math.abs(point.y - other.y);

                const distance = Math.max(dx, dy);

                nearest = Math.min(nearest, distance);
            }
        }

        const limit = Math.min(nominalSize, nearest * separation);

        limits.set(id, Math.max(0.001, limit));
    }

    return limits;
}


function createTopologyVertex(
    vertex,
    position,
    size,
    commodities = []
) {
    const {x, y} = position;

    let node;

    if (!commodities.length) {
        node = svgEl('rect', {
            x: x - size / 2,
            y: y - size / 2,
            width: size,
            height: size,
            rx: 0,
            fill: '#1b1b1e',
            class: 'studio-topology-node'
        });

    } else {
        node = svgEl('g', {
            class:
                'studio-topology-node studio-commodity-node',

            transform: `translate(${x}, ${y})`
        });

        const innerColor = commodities.length === 1
            ? commodities[0].color
            : '#ffffff';

        const outer = svgEl('circle', {
            cx: 0,
            cy: 0,
            r: size / 2,
            class: 'studio-commodity-outer'
        });

        const inner = svgEl('circle', {
            cx: 0,
            cy: 0,
            r: size * 0.27,
            class: 'studio-commodity-inner'
        });

        // Override the legacy generic SVG circle styling.
        outer.style.fill = '#1b1b1e';
        outer.style.stroke = 'none';

        inner.style.fill = innerColor;
        inner.style.stroke = 'none';

        node.dataset.commodityCount =
            String(commodities.length);

        node.dataset.commodityColor = innerColor;

        node.append(outer, inner);
    }

    // Preserve the existing vertex interaction contract.
    node.dataset.vertexId = String(vertex);
    node.dataset.x = String(x);
    node.dataset.y = String(y);
    node.dataset.sizeLimit = String(size);

    const title = svgEl('title', {});

    const descriptions = commodities.map(commodity =>
        `${commodity.source} → ${commodity.target}` +
        ` · Demand ×${commodity.factor.toFixed(2)}`
    );

    title.textContent = [
        `Vertex ${vertex}`,
        ...descriptions
    ].join('\n');

    node.appendChild(title);

    return node;
}


function drawGraph(links, options = {}) {
    const svg = $('graph');
    svg.replaceChildren();
    resetGraphView();
    // Baseline links preserve physical topology and the position of failed edges.
    // The inspector must use the measured *current* links for survivors.
    const topologyLinks = options.baselineLinks || links;
    const explicitBaseline = Array.isArray(options.baselineLinks);

    window.stitchTopologyBaseline = topologyLinks.map(link => ({
        ...link,

        utilization: explicitBaseline ? link.utilization ?? null : link.baseline_utilization ?? null,

        capacity: explicitBaseline ? link.capacity ?? null : link.baseline_capacity ?? null,

        load: explicitBaseline ? link.load ?? null : link.baseline_load ?? null
    }));
    window.stitchTopologyCurrent = links.map(link => ({...link}));

    window.stitchTopologyFailed = [...(options.failedIds || [])];

    window.stitchTopologyCritical = [...(options.criticalIds || [])];
    const executedWorkspace = options.workspace
        ? structuredClone(options.workspace)
        : null;

    window.stitchTopologyWorkspace = executedWorkspace;

    const configuredCapacityIds = new Set(
        (executedWorkspace?.capacity_upgrades || [])
            .filter(upgrade => upgrade.factor !== 1)
            .map(upgrade => Number(upgrade.edge_id))
    );

    const commodityEndpoints =
        topologyCommodityEndpoints(executedWorkspace);
    const measuredById = new Map(links.map(link => [link.edge_id, link]));
    const failedIds = new Set(options.failedIds || []);
    topologyFailureEdgeId = failedIds.size === 1 ? [...failedIds][0] : null;
    topologyDisplayedLinks = topologyLinks.map(link => failedIds.has(link.edge_id) ? {
        ...link, topology_failed: true
    } : (measuredById.get(link.edge_id) || {...link, topology_unmeasured: true}));
    // Keep selections only while their links remain present in the displayed graph.
    for (const id of topologySelectedIds) {
        if (!topologyLinks.some(link => link.edge_id === id)) topologySelectedIds.delete(id);
    }
    updateTopologyInspector();
    const selection = selectTopologyLinks(topologyLinks);
    const analysis = $('large-network-analysis');
    analysis.hidden = !selection.large;
    $('topology-mode').textContent = selection.large ? 'Topology + bottleneck ranking' : '';
    if (selection.large) {
        $('topology-summary').textContent = `All ${topologyLinks.length} physical links drawn. ` + `Use zoom and pan to explore connectivity. Ranked results are listed below.`;
    }
    if (!topologyLinks.length) return;
    const positions = topologyLayout(topologyLinks);
    const vertices = [...positions.keys()];
    const failed = topologyLinks.filter(l => failedIds.has(l.edge_id));
    const survivors = links.filter(l => !failedIds.has(l.edge_id));

    const baselineById = new Map(window.stitchTopologyBaseline.map(link => [link.edge_id, link]));

    function addLine(l, isFailed) {
        const a = positions.get(l.source), b = positions.get(l.target);
        if (!a || !b) return;
        const util = Number(l.utilization);

        const baseline = baselineById.get(l.edge_id);

        const capacityChangedInAnalysis =
            Number.isFinite(baseline?.capacity) &&
            Number.isFinite(l.capacity) &&
            baseline.capacity !== l.capacity;

        const capacityConfiguredInWorkspace =
            configuredCapacityIds.has(l.edge_id);

        const modified =
            !isFailed &&
            (
                capacityChangedInAnalysis ||
                capacityConfiguredInWorkspace
            );

        const line = svgEl('line', {
            x1: a.x, y1: a.y, x2: b.x, y2: b.y
        });

        styleTopologyEdge(line, l, {
            failed: isFailed, modified
        });
        if (isFailed) line.dataset.failedEdgeId = String(l.edge_id); else line.dataset.edgeId = String(l.edge_id);

        if (l.edge_id === selectedLinkId && !isFailed) line.classList.add('selected-edge');
        line.addEventListener('click', (event) => {
            if (topologyActive) {
                selectTopologyEdge(l, Boolean(event.shiftKey || event.metaKey || event.ctrlKey));
                return;
            }
            topologySelectedIds.clear();
            if (!isFailed) topologySelectedIds.add(l.edge_id);
            updateTopologyInspector();
            svg.querySelectorAll('line.selected-edge').forEach(el => el.classList.remove('selected-edge'));
            selectedLinkId = isFailed ? null : l.edge_id;
            if (!isFailed) line.classList.add('selected-edge');
            $('edge').value = l.edge_id;
            $('failed-edge').value = l.edge_id;
            $('selected').textContent = isFailed ? `FAILED physical link ${l.edge_id} (${l.source} → ${l.target}) · removed from modified network` : `Selected edge ${l.edge_id} (${l.source} → ${l.target}) · capacity ${l.capacity} · utilization ${Number.isFinite(util) ? util.toFixed(3) : 'N/A'}`;
            $('ask-selected-link').disabled = isFailed || !activeAnalysisContext;
            if (!isFailed && activeAnalysisContext) $('jeylan-status').textContent = `Edge ${l.edge_id} selected · Ready to ask Jeylan`;
        });
        svg.appendChild(line);
    }

    for (const l of survivors) addLine(l, false);
    for (const l of failed) addLine(l, true);

    const large = vertices.length > 40;

    const nominalSize = large ? 4 : 7;
    const commoditySize = nominalSize * 1.5;

    const sizeLimits = topologyNodeSizeLimits(
        positions,
        commoditySize
    );

    for (const v of vertices) {
        const p = positions.get(v);

        const commodities =
            commodityEndpoints.get(Number(v)) || [];

        const preferredSize = commodities.length
            ? commoditySize
            : nominalSize;

        const size = Math.min(
            preferredSize,
            sizeLimits.get(v)
        );

        const node = createTopologyVertex(
            v,
            p,
            size,
            commodities
        );

        svg.appendChild(node);

        const label = svgEl('text', {
            x: p.x + 8,
            y: p.y - 7,
            class: 'studio-topology-node-label'
        });

        label.textContent = String(v);

        svg.appendChild(label);
    }

    $('empty').hidden = true;
    syncTopologyEdgeSelection();
    if (window.stitchRefreshCommodityOverlay) window.stitchRefreshCommodityOverlay();
    if (window.stitchRefreshTopology) window.stitchRefreshTopology();
}