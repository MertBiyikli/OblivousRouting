function setGraphView(x, y, width, height) {
    const minWidth = GRAPH_MIN_VIEW_WIDTH;
    const maxWidth = 1440;
    width = Math.min(maxWidth, Math.max(minWidth, width));
    height = width * GRAPH_BOUNDS.height / GRAPH_BOUNDS.width;
    graphView = {x, y, width, height};
    $('graph').setAttribute('viewBox', `${x} ${y} ${width} ${height}`);
    const baselineGraph = document.getElementById('stitch-baseline-graph');
    if (baselineGraph) baselineGraph.setAttribute('viewBox', `${x} ${y} ${width} ${height}`);
    scheduleGraphPresentation();
}

const GRAPH_MIN_VIEW_WIDTH = 24;

let graphPresentationFrame = null;


/**
 * Adapt vertex dimensions to the current SVG scale.
 */
function scaleTopologyNodes(svg) {
    if (!svg) return;

    const matrix = svg.getScreenCTM();

    if (!matrix) return;

    const scale = Math.hypot(matrix.a, matrix.b);

    if (!Number.isFinite(scale) || scale <= 0) return;


    function scaleTopologyNodes(svg) {
        if (!svg) return;

        const matrix = svg.getScreenCTM();

        if (!matrix) return;

        const scale = Math.hypot(matrix.a, matrix.b);

        if (!Number.isFinite(scale) || scale <= 0) {
            return;
        }

        const nodes = svg.querySelectorAll(
            '.studio-topology-node[data-size-limit]'
        );

        const maxScreenSize = nodes.length > 40 ? 6 : 8;

        for (const node of nodes) {
            const x = Number(node.dataset.x);
            const y = Number(node.dataset.y);

            const limit = Number(node.dataset.sizeLimit);

            const isCommodity = node.classList.contains(
                'studio-commodity-node'
            );

            const screenLimit = isCommodity
                ? maxScreenSize * 1.5
                : maxScreenSize;

            const size = Math.min(
                limit,
                screenLimit / scale
            );

            if (isCommodity) {
                const outer = node.querySelector(
                    '.studio-commodity-outer'
                );

                const inner = node.querySelector(
                    '.studio-commodity-inner'
                );

                outer?.setAttribute('r', size / 2);
                inner?.setAttribute('r', size * 0.27);

            } else {
                node.setAttribute('x', x - size / 2);
                node.setAttribute('y', y - size / 2);

                node.setAttribute('width', size);
                node.setAttribute('height', size);
            }
        }
    }


    const maxScreenSize = nodes.length > 40 ? 6 : 8;

    for (const node of nodes) {
        const x = Number(node.dataset.x);
        const y = Number(node.dataset.y);

        const limit = Number(node.dataset.sizeLimit);

        const size = Math.min(limit, maxScreenSize / scale);

        node.setAttribute('x', x - size / 2);
        node.setAttribute('y', y - size / 2);

        node.setAttribute('width', size);
        node.setAttribute('height', size);
    }
}


/**
 * Refresh visual dimensions at most once per frame.
 *
 * Does not recompute routing, layout or telemetry.
 */
function scheduleGraphPresentation() {
    if (graphPresentationFrame !== null) return;

    graphPresentationFrame = requestAnimationFrame(() => {
        graphPresentationFrame = null;

        scaleTopologyNodes($('graph'));

        scaleTopologyNodes($('stitch-baseline-graph'));

        window.stitchRefreshDifferenceLabels?.();
    });
}

function resetGraphView() {
    const svg = $('graph');
    const nodes = [...svg.querySelectorAll('[data-vertex-id]')];

    if (!nodes.length) {
        setGraphView(0, 0, GRAPH_BOUNDS.width, GRAPH_BOUNDS.height);
        return;
    }

    const xs = nodes.map(node => Number(node.dataset.x));
    const ys = nodes.map(node => Number(node.dataset.y));

    const minX = Math.min(...xs);
    const maxX = Math.max(...xs);
    const minY = Math.min(...ys);
    const maxY = Math.max(...ys);

    const svgRect = svg.getBoundingClientRect();
    const inspector = $('topology-inspector');

    let reservedRight = 0;

    if (document.body.classList.contains('topology-view') && inspector) {
        const inspectorRect = inspector.getBoundingClientRect();

        if (inspectorRect.width > 0 && inspectorRect.right > svgRect.left && inspectorRect.left < svgRect.right) {
            reservedRight = Math.max(0, svgRect.right - inspectorRect.left + 16);
        }
    }

    const usableWidth = Math.max(1, svgRect.width - reservedRight);

    const padding = 30;
    const contentWidth = Math.max(1, maxX - minX + 2 * padding);
    const contentHeight = Math.max(1, maxY - minY + 2 * padding);

    const aspect = GRAPH_BOUNDS.width / GRAPH_BOUNDS.height;

    const width = Math.max(contentWidth, contentHeight * aspect);

    const height = width / aspect;

    const centerX = (minX + maxX) / 2;
    const centerY = (minY + maxY) / 2;

    const shiftX = reservedRight > 0 ? (reservedRight / Math.max(1, svgRect.width)) * width / 2 : 0;

    setGraphView(centerX - width / 2 + shiftX, centerY - height / 2, width, height);
}

function zoomGraph(factor, anchorX = 360, anchorY = 170) {
    const old = graphView;
    const width = Math.min(1440, Math.max(GRAPH_MIN_VIEW_WIDTH, old.width * factor));
    const ratio = width / old.width;
    setGraphView(anchorX - (anchorX - old.x) * ratio, anchorY - (anchorY - old.y) * ratio, width, old.height * ratio);
}

function graphCoordinates(svg, clientX, clientY) {
    const point = svg.createSVGPoint();
    point.x = clientX;
    point.y = clientY;

    const transform = svg.getScreenCTM();

    if (!transform) return null;

    return point.matrixTransform(transform.inverse());
}

function attachGraphNavigation(svg) {
    if (!svg) return;

    svg.style.touchAction = 'none';

    svg.addEventListener('wheel', event => {
        event.preventDefault();

        const anchor = graphCoordinates(svg, event.clientX, event.clientY);

        if (!anchor) return;

        zoomGraph(event.deltaY < 0 ? 0.86 : 1.16, anchor.x, anchor.y);
    }, {passive: false});

    svg.addEventListener('pointerdown', event => {
        if (event.button !== 0 || graphPan) return;

        // Keep link and vertex selection available.
        if (event.target.closest('line, [data-vertex-id], circle, text')) return;

        const anchor = graphCoordinates(svg, event.clientX, event.clientY);

        if (!anchor) return;

        graphPan = {
            svg, pointerId: event.pointerId, anchor
        };

        svg.setPointerCapture(event.pointerId);
    });

    svg.addEventListener('pointermove', event => {
        if (!graphPan || graphPan.svg !== svg || graphPan.pointerId !== event.pointerId) {
            return;
        }

        const current = graphCoordinates(svg, event.clientX, event.clientY);

        if (!current) return;

        setGraphView(graphView.x + graphPan.anchor.x - current.x, graphView.y + graphPan.anchor.y - current.y, graphView.width, graphView.height);
    });

    function stopPan(event) {
        if (!graphPan || graphPan.svg !== svg || graphPan.pointerId !== event.pointerId) {
            return;
        }

        graphPan = null;

        if (svg.hasPointerCapture(event.pointerId)) {
            svg.releasePointerCapture(event.pointerId);
        }
    }

    svg.addEventListener('pointerup', stopPan);
    svg.addEventListener('pointercancel', stopPan);
    svg.addEventListener('lostpointercapture', stopPan);
}