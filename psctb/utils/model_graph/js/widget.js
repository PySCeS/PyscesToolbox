// ModelGraph widget view (anywidget ES module).
//
// The Python side (_widget.py) puts d3.bundle.js in front of this file, which defines a
// module-scoped `d3` (selection, force, drag). State comes from the synced traits:
//   nodes  list of {id, label, shape ('circle'|'rect'), r, fill, stroke, strokewidth,
//          color, font_size, dx, dy, x, y, fixed}
//   links  list of {source, target, name, stroke, strokewidth, marker_end, marker_mid,
//          distance, strength}
//   width, height, straight_links, show_color_legend
// Positions live here: x/y from Python are only used when a node first appears, so
// re-styling (e.g. highlighting a control pattern) keeps the current layout. The two
// buttons send {event: 'layout', positions: {id: [x, y]}} (snapped to the grid, as
// drawn) and {event: 'svg', svg}.

const SVG_NS = 'http://www.w3.org/2000/svg';
const GRID = 25;
const MARKERS = {
  arrowhead: { refX: 10, refY: 2, w: 8, h: 6, d: 'M 0,0 V 4 L6,2 Z', fill: null },
  arrowheadlarge: { refX: 10, refY: 2, w: 0.8, h: 0.6, d: 'M 0,0 V 4 L6,2 Z', fill: null },
  dagger: { refX: 8, refY: 2.5, w: 9, h: 7, d: 'M 0,0 V 5 H 0.75 V 0 Z', fill: 'gray' },
};
// Control pattern percentage legend, 90-100 % at the top (ModelGraph.RGB_RGB_RGB_).
const SPECTRAL = [
  'rgb(158,1,66)', 'rgb(213,62,79)', 'rgb(244,109,67)', 'rgb(253,174,97)',
  'rgb(254,224,139)', 'rgb(230,245,152)', 'rgb(171,221,164)', 'rgb(102,194,165)',
  'rgb(50,136,189)', 'rgb(94,79,162)',
];

const snap = (v) => {
  const r = ((v % GRID) + GRID) % GRID;
  return r > GRID / 2 ? v + GRID - r : v - r;
};
const px = (v) => (typeof v === 'number' ? `${v}px` : v);
const isNum = (v) => typeof v === 'number' && Number.isFinite(v);

// Curved link path as in the original widget: quadratic Bezier whose control point is
// pulled towards one end; straight when aligned or when straight_links is set.
function linkPath(d, straight) {
  const sx = snap(d.source.x), sy = snap(d.source.y);
  const tx = snap(d.target.x), ty = snap(d.target.y);
  const dx = sx - tx, dy = sy - ty;
  let ratio = 500, cx, cy;
  if (Math.abs(dx / dy) > 1) {
    ratio = ratio / (dx / dy);
    cx = d.source.x + dx / ratio;
    cy = d.target.y + dy / ratio;
  } else if (Math.abs(dx / dy) < 1) {
    ratio = ratio * (dx / dy);
    cx = d.target.x + dx / ratio;
    cy = d.source.y + dy / ratio;
  }
  if (dx === 0 || dy === 0 || Math.abs(dx / dy) === 1 || straight) {
    cx = sx;
    cy = sy;
  }
  return `M${sx},${sy} Q${cx},${cy}, ${tx},${ty}`;
}

function render({ model, el }) {
  const uid = 'psctb-mg-' + Math.random().toString(36).slice(2, 10);
  const ref = (name) => `url(#${uid}-${name})`;

  const svg = d3.select(el).append('svg');
  const defs = svg.append('defs');
  for (const [name, m] of Object.entries(MARKERS)) {
    const path = defs.append('marker')
      .attr('id', `${uid}-${name}`)
      .attr('viewBox', '0 0 5 5')
      .attr('refX', m.refX).attr('refY', m.refY)
      .attr('markerWidth', m.w).attr('markerHeight', m.h)
      .attr('orient', 'auto')
      .append('path').attr('d', m.d);
    if (m.fill) path.attr('fill', m.fill);
  }
  const grad = defs.append('linearGradient')
    .attr('id', `${uid}-spectral`)
    .attr('x1', '0%').attr('x2', '0%').attr('y1', '0%').attr('y2', '100%');
  SPECTRAL.forEach((colour, i) => {
    grad.append('stop').attr('offset', `${i * 10}%`).attr('stop-color', colour);
    grad.append('stop').attr('offset', `${(i + 1) * 10}%`).attr('stop-color', colour);
  });

  const linkLayer = svg.append('g');
  const nodeLayer = svg.append('g');
  const legendLayer = svg.append('g');

  const buttons = d3.select(el).append('div');
  const button = (text, onClick) =>
    buttons.append('button')
      .attr('class', 'jupyter-button widget-button')
      .style('margin', '4px 4px 0 0')
      .text(text)
      .on('click', onClick);

  let nodes = []; // also read by gravity() below
  let links = [];
  const byId = new Map();

  const sim = d3.forceSimulation()
    .force('charge', d3.forceManyBody().strength((d) => (isNum(d.charge) ? d.charge : -280)))
    .force('link', d3.forceLink()
      .id((d) => d.id)
      .distance((d) => (isNum(d.distance) ? d.distance : 30))
      .strength((d) => (isNum(d.strength) ? d.strength : 0.3)))
    .force('gravity', gravity)
    .on('tick', draw);

  // d3 v3's force layout pulled every node towards the centre (gravity 0.1); d3 v7 has
  // no such default, so free nodes would drift out of view.
  function gravity(alpha) {
    const cx = model.get('width') / 2;
    const cy = (model.get('height') - 30) / 2;
    for (const d of nodes) {
      d.vx += (cx - d.x) * 0.1 * alpha;
      d.vy += (cy - d.y) * 0.1 * alpha;
    }
  }

  function pin(d) {
    if (d.fixed) {
      d.fx = d.x;
      d.fy = d.y;
    } else {
      d.fx = null;
      d.fy = null;
    }
  }

  const dragBehaviour = d3.drag()
    .on('start', (event) => {
      if (!event.active) sim.alphaTarget(0.3).restart();
    })
    .on('drag', (event, d) => {
      d.x = d.fx = event.x;
      d.y = d.fy = event.y;
      draw();
    })
    .on('end', (event, d) => {
      if (!event.active) sim.alphaTarget(0);
      pin(d);
    });

  function draw() {
    const straight = model.get('straight_links');
    linkLayer.selectAll('path').attr('d', (d) => linkPath(d, straight));
    nodeLayer.selectAll('g.gnode')
      .attr('transform', (d) => `translate(${snap(d.x)},${snap(d.y)})`);
  }

  function size() {
    svg.attr('width', model.get('width')).attr('height', model.get('height') - 30);
  }

  function update() {
    const width = model.get('width');
    const height = model.get('height') - 30;
    nodes = model.get('nodes').map((spec) => {
      let d = byId.get(spec.id);
      if (!d) {
        d = {
          id: spec.id,
          x: isNum(spec.x) ? spec.x : Math.random() * width,
          y: isNum(spec.y) ? spec.y : Math.random() * height,
        };
      }
      for (const [k, v] of Object.entries(spec)) {
        if (k !== 'x' && k !== 'y' && k !== 'id') d[k] = v;
      }
      pin(d);
      return d;
    });
    byId.clear();
    for (const d of nodes) byId.set(d.id, d);
    links = model.get('links')
      .filter((l) => byId.has(l.source) && byId.has(l.target))
      .map((l) => ({ ...l }));

    sim.nodes(nodes);
    sim.force('link').links(links);

    linkLayer.selectAll('path')
      .data(links)
      .join('path')
      .style('fill', 'none')
      .style('stroke', (d) => d.stroke ?? '#999')
      .style('stroke-width', (d) => px(d.strokewidth ?? '1.5px'))
      .attr('stroke-linecap', 'round')
      .attr('stroke-dasharray', (d) => (d.marker_end === 'dagger' ? '5,5' : null))
      .attr('marker-end', (d) => (d.marker_end in MARKERS ? ref(d.marker_end) : null))
      .attr('marker-mid', (d) => (d.marker_mid in MARKERS ? ref(d.marker_mid) : null));

    const gnode = nodeLayer.selectAll('g.gnode')
      .data(nodes, (d) => d.id)
      .join((enter) => {
        const g = enter.append('g').attr('class', 'gnode').style('cursor', 'move');
        g.append((d) => document.createElementNS(SVG_NS, d.shape === 'rect' ? 'rect' : 'circle'));
        g.append('text');
        return g;
      })
      .call(dragBehaviour);

    gnode.select('circle').attr('r', (d) => d.r ?? 8);
    gnode.select('rect')
      .attr('width', (d) => 2 * (d.r ?? 8)).attr('height', (d) => 2 * (d.r ?? 8))
      .attr('x', (d) => -(d.r ?? 8)).attr('y', (d) => -(d.r ?? 8));
    gnode.selectAll('circle, rect')
      .style('fill', (d) => d.fill ?? '#1f77b4')
      .style('stroke', (d) => d.stroke ?? '#fff')
      .style('stroke-width', (d) => px(d.strokewidth ?? '1.5px'));
    gnode.select('text')
      .text((d) => d.label ?? '')
      .attr('font-family', 'sans-serif')
      .style('font-size', (d) => px(d.font_size ?? '11pt'))
      .style('fill', (d) => d.color ?? 'white')
      .attr('dx', (d) => d.dx ?? 0)
      .attr('dy', (d) => d.dy ?? 5)
      .style('pointer-events', 'none');

    sim.alpha(1).restart();
    draw();
  }

  function legend() {
    legendLayer.selectAll('*').remove();
    if (!model.get('show_color_legend')) return;
    const height = 300, width = 25;
    legendLayer.append('rect')
      .attr('width', width).attr('height', height)
      .style('fill', ref('spectral'));
    for (let i = 0; i < 10; i++) {
      const hi = 100 - 10 * i;
      const text = i === 0 ? '90 - 100' : `${hi - 10} - ${hi - 1}`;
      legendLayer.append('text')
        .text(text)
        .attr('font-size', '15px').attr('font-family', 'sans-serif').attr('fill', 'black')
        .attr('x', width + 5)
        .attr('y', (height / 10) * (i + 1) - 10);
    }
  }

  function saveLayout() {
    const positions = {};
    // Grid positions, as drawn (dragging works with unsnapped coordinates).
    for (const d of nodes) positions[d.id] = [snap(d.x), snap(d.y)];
    model.send({ event: 'layout', positions });
  }

  function saveImage() {
    let source = new XMLSerializer().serializeToString(svg.node());
    if (!/^<svg[^>]+xmlns="http:\/\/www\.w3\.org\/2000\/svg"/.test(source)) {
      source = source.replace(/^<svg/, `<svg xmlns="${SVG_NS}"`);
    }
    if (!/^<svg[^>]+xmlns:xlink=/.test(source)) {
      source = source.replace(/^<svg/, '<svg xmlns:xlink="http://www.w3.org/1999/xlink"');
    }
    model.send({ event: 'svg', svg: '<?xml version="1.0" standalone="no"?>\r\n' + source });
  }

  button('Save Layout', saveLayout);
  button('Save Image', saveImage);

  const handlers = [
    ['change:nodes', update],
    ['change:links', update],
    ['change:width', size],
    ['change:height', size],
    ['change:straight_links', draw],
    ['change:show_color_legend', legend],
  ];
  for (const [event, handler] of handlers) model.on(event, handler);

  size();
  update();
  legend();

  return () => {
    sim.stop();
    for (const [event, handler] of handlers) model.off(event, handler);
  };
}

export default { render };
