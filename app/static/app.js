/* Prototype UI: demo relationships are illustrative, not computed MS/MS similarities. */
'use strict';

let cy;
let currentPayload;
const slider = document.getElementById('similaritySlider');
const thresholdValue = document.getElementById('thresholdValue');
const search = document.getElementById('nodeSearch');

function elem(tag, className, text) {
  const e = document.createElement(tag);
  if (className) e.className = className;
  if (text !== undefined) e.textContent = String(text);
  return e;
}

function detailRow(label, value) {
  const row = elem('div', 'detail-row');
  row.append(elem('span', 'key', label), elem('span', 'value', value ?? 'Not available'));
  return row;
}

function inspectNode(data) {
  const wrapper = elem('div');
  wrapper.append(elem('div', 'detail-kind', 'MOLECULAR FEATURE'));
  wrapper.append(elem('h3', 'details-title', data.id));
  wrapper.append(elem('div', 'details-sub', data.annotated ? 'Illustrative annotation candidate' : 'Unannotated feature'));
  wrapper.append(detailRow('m/z', data.mz.toFixed(4)));
  wrapper.append(detailRow('Retention time', `${data.rt_min.toFixed(2)} min`));
  wrapper.append(detailRow('Polarity', data.polarity));
  wrapper.append(detailRow('Annotation', data.annotation || 'Unannotated'));
  wrapper.append(elem('p', 'caution', 'All displayed values are synthetic. Candidate annotations are not confirmed chemical identifications.'));
  document.getElementById('details').replaceChildren(wrapper);
}

function inspectEdge(data) {
  const wrapper = elem('div');
  wrapper.append(elem('div', 'detail-kind', 'WEIGHTED RELATIONSHIP'));
  wrapper.append(elem('h3', 'details-title', `${data.source} ↔ ${data.target}`));
  wrapper.append(elem('div', 'details-sub', 'Synthetic relationship weight'));
  wrapper.append(detailRow('Source feature', data.source));
  wrapper.append(detailRow('Target feature', data.target));
  wrapper.append(detailRow('Illustrative score', data.score.toFixed(2)));
  wrapper.append(elem('p', 'caution', 'This number is an illustrative graph weight, not a calculated spectral cosine score. Future versions will store matched fragment evidence and scoring parameters.'));
  document.getElementById('details').replaceChildren(wrapper);
}

async function refresh() {
  const threshold = Number(slider.value);
  thresholdValue.textContent = threshold.toFixed(2);
  try {
    const response = await fetch(`/api/network?min_similarity=${threshold.toFixed(2)}`);
    if (!response.ok) throw new Error(`HTTP ${response.status}`);
    currentPayload = await response.json();
  } catch (error) {
    document.getElementById('network').replaceChildren(elem('div', 'graph-loading', `Cannot load graph: ${error.message}`));
    return;
  }

  document.getElementById('statFeatures').textContent = currentPayload.stats.features;
  document.getElementById('statEdges').textContent = currentPayload.stats.edges;
  document.getElementById('statComponents').textContent = currentPayload.stats.connected_components;
  document.getElementById('statAnnotated').textContent = currentPayload.stats.annotated_candidates;

  if (typeof cytoscape === 'undefined') {
    document.getElementById('network').replaceChildren(elem('div', 'graph-loading', 'Cytoscape.js could not load. Check your internet connection.'));
    return;
  }

  if (cy) cy.destroy();
  document.getElementById('network').replaceChildren();
  cy = cytoscape({
    container: document.getElementById('network'),
    elements: [
      ...currentPayload.nodes.map(feature => ({ group: 'nodes', data: feature })),
      ...currentPayload.edges.map(edge => ({ group: 'edges', data: edge })),
    ],
    style: [
      { selector: 'node', style: { 'background-color': '#a8bdc5', label: 'data(id)', 'font-size': 11, 'font-weight': 600, 'color': '#4b6775', 'text-valign': 'bottom', 'text-margin-y': 7, 'width': 31, 'height': 31, 'border-width': 2, 'border-color': '#fff' } },
      { selector: 'node[?annotated]', style: { 'background-color': '#287f75', 'width': 37, 'height': 37 } },
      { selector: 'edge', style: { 'width': 'mapData(score, 0.3, 1.0, 1.1, 3.5)', 'line-color': '#bbcdd0', 'curve-style': 'bezier', 'opacity': .85 } },
      { selector: 'node:selected', style: { 'border-width': 4, 'border-color': '#9fddd0' } },
      { selector: 'edge:selected', style: { 'line-color': '#2e9d86', 'width': 5 } },
      { selector: '.muted', style: { 'opacity': .14 } },
    ],
    layout: { name: 'cose', idealEdgeLength: 105, nodeRepulsion: 240000, componentSpacing: 110, padding: 38, animate: false },
    wheelSensitivity: 0.19,
  });
  cy.on('tap', 'node', event => inspectNode(event.target.data()));
  cy.on('tap', 'edge', event => inspectEdge(event.target.data()));
  cy.on('tap', event => {
    if (event.target === cy) showEmptyInspector();
  });
  highlightSearch();
}

function showEmptyInspector() {
  const wrapper = elem('div', 'empty-inspector');
  wrapper.append(elem('div', 'empty-icon', '◎'), elem('h3', '', 'Nothing selected'), elem('p', '', 'Select a node or relationship in the graph to inspect its details.'));
  document.getElementById('details').replaceChildren(wrapper);
}

function highlightSearch() {
  if (!cy) return;
  const query = search.value.trim().toUpperCase();
  cy.elements().removeClass('muted');
  if (!query) return;
  const matches = cy.nodes().filter(node => node.id().toUpperCase().includes(query));
  if (!matches.length) return;
  cy.elements().addClass('muted');
  matches.removeClass('muted');
  matches.connectedEdges().removeClass('muted');
  cy.animate({ fit: { eles: matches, padding: 130 }, duration: 250 });
}

slider.addEventListener('input', () => { thresholdValue.textContent = Number(slider.value).toFixed(2); });
slider.addEventListener('change', () => { refresh(); showEmptyInspector(); });
search.addEventListener('input', highlightSearch);
document.getElementById('resetViewBtn').addEventListener('click', () => { if (cy) cy.fit(undefined, 40); });
document.getElementById('exportBtn').addEventListener('click', () => { window.location.href = `/api/network/export?min_similarity=${Number(slider.value).toFixed(2)}`; });
refresh();
