"use strict";

const dataset = window.catalogIndex;
const byId = id => document.getElementById(id);
const detail = byId("detail");
const grades = ["Good", "Medium", "Poor"];
const pageSize = 10;
const chunkSize = {reaction: 64, route: 80};
const number = new Intl.NumberFormat("en");
const state = {view: "routes", grade: "", page: 0, selection: null, reactionFilter: null};
let matches = [];
let detailRevision = 0;
const chunkRequests = new Map();
window.catalogChunks = Object.create(null);

const summaries = {
  reactions: ["Reviewed procedure, conditions and yield", "Usable structures with evidence gaps", "Source structure or mapping issues"],
  routes: ["Every step has good evidence", "At least one evidence gap or inferred link", "At least one poor step or route-level issue"],
};
const mapLabels = {
  absent: "No source atom maps", partial: "Partial source atom maps",
  conflicting: "Conflicting source atom maps",
  product_heavy_atoms_linked: "Product heavy atoms consistently linked by source maps",
};
const terminusLabels = {
  depth_limited: "Depth limit", precursor_unresolved: "Precursor unresolved",
  cycle_detected: "Cycle stopped", branch_limited: "Branch limit",
};

function node(tag, className = "", content) {
  const result = document.createElement(tag);
  if (className) result.className = className;
  if (content !== undefined && content !== null) result.append(content);
  return result;
}

function pill(value, style = "") {
  return node("span", ["pill", style].filter(Boolean).join(" "), value);
}

function gradePill(grade) {
  return pill(grade, grade.toLowerCase());
}

function image(id, alt = "") {
  if (id === null || id === undefined) return null;
  const picture = node("img");
  picture.src = "assets/molecules/" + id + ".svg";
  picture.alt = alt;
  picture.loading = "lazy";
  return picture;
}

function anchor(href, text) {
  const link = node("a", "", text);
  link.href = href;
  return link;
}

function sourceLink(item) {
  const publication = item.publication;
  let href = null;
  if (publication && /^10\.\d+\//.test(publication)) {
    href = "https://doi.org/" + publication;
  } else if (item.source === "uspto" && publication) {
    href = "https://patents.google.com/?q=" + encodeURIComponent(publication);
  } else if (item.origin && /^https:\/\//.test(item.origin)) {
    href = item.origin;
  }
  if (!href) return publication || item.source_id;
  const link = anchor(href, publication || dataset.sources[item.source]);
  link.target = "_blank";
  link.rel = "noopener noreferrer";
  return link;
}

function load(kind, id) {
  const chunk = kind + "-" + Math.floor(id / chunkSize[kind]);
  if (!chunkRequests.has(chunk)) {
    const script = node("script");
    script.src = "assets/" + chunk + ".js";
    chunkRequests.set(chunk, new Promise((resolve, reject) => {
      script.onload = () => resolve(window.catalogChunks[chunk]);
      script.onerror = () => reject(new Error("Missing catalog data file " + chunk));
      document.head.append(script);
    }));
  }
  return chunkRequests.get(chunk).then(rows => rows[id % chunkSize[kind]]);
}

function keyOf(view) {
  return view === "routes" ? "route" : "reaction";
}

function urlFor(view, id) {
  return "#" + keyOf(view) + "=" + dataset[view][id].id;
}

function expandable(title, content) {
  const box = node("details", "details");
  box.append(node("summary", "", title), content);
  return box;
}

function formatValue(value) {
  if (value === null || value === undefined || value === "" || (Array.isArray(value) && !value.length)) return "Not reported";
  if (value instanceof Node) return value;
  if (Array.isArray(value) && value.every(item => typeof item === "string")) return value.join(", ");
  if (typeof value === "object") return node("pre", "", JSON.stringify(value, null, 2));
  return String(value);
}

function metadata(rows) {
  const list = node("dl", "metadata");
  for (const [label, value] of rows) {
    list.append(node("dt", "", label), node("dd", "", formatValue(value)));
  }
  return list;
}

function showMolecule(molecule, label) {
  const content = byId("molecule-detail");
  byId("molecule-title").textContent = label;
  content.replaceChildren();
  const picture = image(molecule.drawing, label);
  if (picture) {
    picture.loading = "eager";
    content.append(picture);
  } else {
    content.append(node("p", "note", "A 2D structure is unavailable for this source participant."));
  }
  content.append(metadata([
    ["Displayed SMILES", molecule.smiles],
    ["Source structure", molecule.source && node("pre", "", molecule.source)],
    ["Source format", molecule.format],
    ["Parent InChIKey", molecule.inchikey],
    ["Source role", molecule.source_role],
    ["Source positions", molecule.locations],
  ]));
  if (molecule.fallback) content.append(node("p", "note", "Showing the retained standardized parent. The source structure could not be drawn."));
  byId("molecule-dialog").showModal();
}

function moleculeCard(molecule, label, selected) {
  const button = node("button", "molecule" + (selected ? " selected-product" : ""));
  button.type = "button";
  button.ariaLabel = "Inspect " + label;
  const picture = image(molecule.drawing, label);
  if (picture) button.append(picture);
  else button.append(node("span", "missing", molecule.smiles ? "Drawing unavailable" : "Structure unavailable"));
  button.append(node("span", "", label + (molecule.fallback ? " · parent depiction" : "")));
  button.addEventListener("click", () => showMolecule(molecule, label));
  return button;
}

function schemeSide(title, molecules, labelFor, selected = null) {
  const section = node("div");
  section.append(node("p", "side-title", title));
  const grid = node("div", "molecules");
  molecules.forEach((mol, i) => grid.append(moleculeCard(mol, labelFor(mol, i), i === selected)));
  if (!molecules.length) grid.append(node("p", "meta-copy", "No structures supplied"));
  section.append(grid);
  return section;
}

function evidenceDetails(item) {
  const area = node("div");
  const reasons = node("ul", "link-list");
  for (const reason of item.reasons) reasons.append(node("li", "", dataset.counts.quality_reasons[reason]));
  area.append(reasons, metadata([
    ["Mapping", mapLabels[item.mapping]],
    ["Unaccounted elements", item.missing_elements.length ? item.missing_elements.join(", ") : "None flagged"],
    ["AFM training", dataset.afm_status],
    ["AFM evaluation", "Eligibility unresolved. Training overlap status: " + item.overlap.join(", ") + "."],
    ["Conditions", item.fields.conditions],
    ["Yield", item.fields.reported_yield],
    ["Reagents", item.fields.reagents],
    ["Solvent", item.fields.solvents],
    ["Stoichiometry", item.fields.stoichiometry],
    ["Publication", sourceLink(item)],
    ["Source record", item.source_id],
    ["Location", item.location],
    ["Licence", item.licence.token],
    ["Attribution", item.licence.attribution],
    ["Reaction ID", item.id],
  ]));
  return expandable("Quality, experimental evidence and source", area);
}

function stepCard(item, reactionId, position = null, productIndex = null, links = [], unchanged = false) {
  const step = node("article", "step");
  if (position !== null) {
    step.id = "route-step-" + position;
    step.tabIndex = -1;
  }
  const head = node("header", "step-header");
  const output = position === 1 ? "Final product" : "Intermediate product";
  const title = position === null ? "Reactants and products" : "Step " + position + " · " + output;
  head.append(node("h3", "", title), gradePill(item.grade), pill(dataset.sources[item.source] || item.source));
  step.append(head);
  const body = node("div", "step-content");
  if (links.length) {
    const targets = [...new Set(links.map(link => link[1]))].sort((a, b) => a - b);
    body.append(node("p", "side-title", "Precursor to step" + (targets.length > 1 ? "s " : " ") + targets.join(", ")));
  }
  if (unchanged) body.append(node("p", "note", "The selected route product already appears among the recorded inputs."));
  const scheme = node("div", "scheme");
  const arrow = node("span", "arrow", "→");
  arrow.setAttribute("aria-label", "yields");
  scheme.append(
    schemeSide("Reactants", item.roles.reactants, (_, i) => "Reactant " + (i + 1)),
    arrow,
    schemeSide("Products", item.roles.products, (_, i) => i === productIndex ? output : "Product " + (i + 1), productIndex),
  );
  body.append(scheme);
  if (item.roles.agents.length) {
    const agentSection = schemeSide("Source-supplied structures", item.roles.agents,
      (mol, i) => (mol.source_role || "Agent").replaceAll("_", " ").toLowerCase() + " " + (i + 1));
    body.append(expandable("Agents and workup structures (" + item.roles.agents.length + ")", agentSection));
  }
  const info = evidenceDetails(item);
  if (position === null) info.open = true;
  body.append(info);
  if (position !== null) body.append(node("p", "in-route", anchor(urlFor("reactions", reactionId), "Open this reaction separately ↗")));
  step.append(body);
  return step;
}

function detailHeader(meta, caption, status = null) {
  const head = node("header", "detail-head");
  const copy = node("div");
  const labels = node("div", "detail-line");
  labels.append(gradePill(meta.grade), pill(meta.type === "reported" ? "Reported" : "Corpus record"));
  if (status) labels.append(pill(status));
  copy.append(labels, node("h2", "", meta.name));
  if (caption) copy.append(node("p", "meta-copy", caption));
  head.append(copy);
  const picture = image(meta.drawing, "Recorded product structure");
  if (picture) head.append(picture);
  return head;
}

function routeHeading(meta, route, detailBody) {
  const caption = "Route " + meta.id.slice(0, 12) + " · " + (dataset.sources[meta.source] || meta.source);
  detailBody.append(detailHeader(meta, caption,
    meta.match === "full_inchikey" ? "Exact ligand identity" : "Connectivity candidate"));
  if (meta.match !== "full_inchikey") {
    detailBody.append(node("p", "note", "The final product shares the ligand’s connectivity. Its full InChIKey differs from the binding-evidence ligand."));
  }
  const metrics = node("div", "metric-row");
  metrics.append(node("span", "metric", number.format(meta.length) + " overall steps"));
  if (meta.depth !== null) metrics.append(node("span", "metric", "Longest linked sequence " + meta.depth));
  metrics.append(node("span", "metric", meta.branches + " branching steps"), node("span", "metric", meta.gaps + " precursor stops"));
  detailBody.append(metrics);
  const byGrade = grades.map(grade => (route.grades[grade] || 0) + " " + grade.toLowerCase()).join(" · ");
  if (meta.depth === null) detailBody.append(node("p", "note", "A cycle exists in the stored link graph. Steps are grouped by distance from the final step."));
  if (meta.type !== "reported" && route.links.length) {
    detailBody.append(node("p", "note", "Corpus-derived links join structures reported in separate reactions. Treat this sequence as a candidate route."));
  }
  detailBody.append(node("p", "meta-copy", "Step grades · " + byGrade));
  const binding = dataset.bindings[meta.ligand];
  const targetList = node("ul", "link-list");
  for (const [protein, domain, organism] of binding?.targets || []) {
    targetList.append(node("li", "", [protein, domain, organism].filter(Boolean).join(" · ")));
  }
  if (!targetList.children.length) targetList.append(node("li", "", "No target labels available"));
  const bindingInfo = node("div");
  bindingInfo.append(node("p", "meta-copy", "Binding-evidence ligand " + meta.ligand), targetList);
  detailBody.append(expandable("Ligand and bromodomain targets", bindingInfo));

  const linkDetails = node("div");
  const connectionList = node("ul", "link-list");
  for (const [upstream, downstream, precursor, basis, evidence] of route.links) {
    const line = "Step " + upstream + " → Step " + downstream + " · "
      + (basis === "documented_route_order" ? "documented" : "corpus-derived") + " · " + precursor;
    connectionList.append(node("li", "", evidence ? line + " · " + evidence : line));
  }
  if (!route.links.length) connectionList.append(node("li", "", "Single step with no linked upstream reactions"));
  linkDetails.append(connectionList);
  const stops = node("ul", "link-list");
  for (const [position, reason, precursor] of route.termini) {
    const label = terminusLabels[reason] || reason;
    stops.append(node("li", "", "Step " + position + " · " + label + (precursor ? " · " + precursor : "")));
  }
  if (stops.children.length) linkDetails.append(node("h3", "", "Precursor stops"), stops);
  detailBody.append(expandable("Route links and precursor stops", linkDetails));
}

function svgElement(tag, attributes = {}) {
  const element = document.createElementNS("http://www.w3.org/2000/svg", tag);
  for (const [name, value] of Object.entries(attributes)) element.setAttribute(name, value);
  return element;
}

function routeMap(route, reactions) {
  const levels = new Map(route.order.map(position => [position, 0]));
  for (const step of route.order) {
    for (const [upstream, downstream] of route.links) {
      if (upstream === step) levels.set(downstream, Math.max(levels.get(downstream), levels.get(upstream) + 1));
    }
  }
  const columns = [];
  for (const [step, level] of levels) {
    (columns[level] ||= []).push(step);
  }
  const width = Math.max(130, columns.length * 74 + 22);
  const height = Math.max(63, Math.max(...columns.map(column => column.length)) * 37 + 16);
  const graph = svgElement("svg", {viewBox: `0 0 ${width} ${height}`, width, height, "aria-label": "Route connections from precursors to final product"});
  const coords = new Map();
  for (const [i, steps] of columns.entries()) {
    steps.sort((a, b) => a - b).forEach((step, j) => coords.set(step, [
      43 + i * 74, height / 2 + (j - (steps.length - 1) / 2) * 37,
    ]));
  }
  for (const [upstream, downstream, , basis] of route.links) {
    const [x1, y1] = coords.get(upstream);
    const [x2, y2] = coords.get(downstream);
    const midpoint = (x1 + x2) / 2;
    const d = `M${x1 + 18},${y1} C${midpoint},${y1} ${midpoint},${y2} ${x2 - 20},${y2}`;
    graph.append(svgElement("path", {d, class: basis === "corpus_derived" ? "inferred-edge" : "reported-edge"}));
    graph.append(svgElement("path", {d: `M${x2 - 25},${y2 - 3} L${x2 - 20},${y2} L${x2 - 25},${y2 + 3}`, class: "reported-edge"}));
  }
  for (const [step, [x, y]] of coords) {
    const grade = reactions[step - 1].grade;
    const link = svgElement("a", {href: "#route-step-" + step, class: "step-node " + grade.toLowerCase(),
      "aria-label": "Go to step " + step + ", " + grade.toLowerCase() + " quality"});
    const label = svgElement("text", {x, y: y + 4, "text-anchor": "middle"});
    label.textContent = step;
    link.append(svgElement("rect", {x: x - 17, y: y - 12, width: 34, height: 24, rx: 5}), label);
    link.addEventListener("click", event => {
      event.preventDefault();
      const card = byId("route-step-" + step);
      card.scrollIntoView({block: "start"});
      card.focus({preventScroll: true});
    });
    graph.append(link);
  }
  const figure = node("figure", "route-map");
  const viewport = node("div", "map-viewport");
  viewport.append(graph);
  figure.append(node("figcaption", "", "Route connections · precursor to product"), viewport);
  return figure;
}

async function routeDetail(id, area) {
  const route = await load("route", id);
  const meta = dataset.routes[id];
  routeHeading(meta, route, area);
  const steps = await Promise.all(route.steps.map(([reaction]) => load("reaction", reaction)));
  if (meta.depth !== null && route.links.length) area.append(routeMap(route, steps));
  for (const position of route.order) {
    const index = position - 1;
    const [reaction, product] = route.steps[index];
    area.append(stepCard(steps[index], reaction, position, product, route.links.filter(link => link[0] === position),
      route.unchanged_product.includes(position)));
  }
}

async function reactionDetail(id, area) {
  const item = await load("reaction", id);
  const meta = dataset.reactions[id];
  area.append(detailHeader(meta, dataset.sources[meta.source] || meta.source));
  area.append(stepCard(item, id));
  const usage = node("div");
  const links = node("p", "in-route");
  for (const route of item.routes.slice(0, 6)) {
    const result = dataset.routes[route];
    links.append(anchor(urlFor("routes", route), result.name + " · " + result.id.slice(0, 8)));
  }
  usage.append(links);
  if (item.routes.length > 6) {
    usage.append(node("p", "in-route", anchor("#uses=" + item.id, "Browse all " + number.format(item.routes.length) + " routes")));
  }
  const inRoutes = expandable("Appears in " + number.format(item.routes.length) + " routes", usage);
  inRoutes.open = true;
  area.append(inRoutes);
}

const searchIndex = {
  routes: dataset.routes.map(item => [
    item.id, item.ligand, item.name, item.publication, dataset.sources[item.source],
    ...(dataset.bindings[item.ligand]?.targets.flat() || []),
  ].join(" ").toLowerCase()),
  reactions: dataset.reactions.map(item => [
    item.id, item.name, item.publication, dataset.sources[item.source], ...item.ligand_labels,
  ].join(" ").toLowerCase()),
};

async function renderDetail() {
  const revision = ++detailRevision;
  if (state.selection === null) {
    detail.setAttribute("aria-busy", "false");
    detail.replaceChildren(node("p", "note", "No records match these filters."));
    return;
  }
  detail.setAttribute("aria-busy", "true");
  detail.replaceChildren(node("p", "meta-copy", "Loading structures…"));
  const area = document.createDocumentFragment();
  try {
    if (state.view === "routes") await routeDetail(state.selection, area);
    else await reactionDetail(state.selection, area);
    if (revision !== detailRevision) return;
    detail.replaceChildren(area);
  } catch (error) {
    if (revision !== detailRevision) return;
    detail.replaceChildren(node("p", "note", error.message));
  } finally {
    if (revision === detailRevision) detail.setAttribute("aria-busy", "false");
  }
}

function renderQuality() {
  const group = byId("quality-cards");
  group.replaceChildren();
  const counts = dataset.counts[state.view === "routes" ? "routes" : "distinct_reactions"];
  for (const [i, grade] of grades.entries()) {
    const button = node("button", "quality-card");
    button.type = "button";
    button.setAttribute("aria-pressed", String(state.grade === grade));
    const top = node("span", "quality-card-head");
    top.append(pill(grade + " quality", grade.toLowerCase()), node("span", "count", number.format(counts[grade] || 0)));
    button.ariaLabel = "Filter " + grade.toLowerCase() + "-quality " + state.view;
    button.append(top, node("small", "", summaries[state.view][i]));
    button.addEventListener("click", () => {
      state.grade = state.grade === grade ? "" : grade;
      filter();
    });
    group.append(button);
  }
}

function renderResults() {
  const host = byId("results");
  host.replaceChildren();
  const list = dataset[state.view];
  const start = state.page * pageSize;
  for (const id of matches.slice(start, start + pageSize)) {
    const item = list[id];
    const button = node("button", "result");
    button.type = "button";
    button.setAttribute("aria-current", String(state.selection === id));
    const picture = image(item.drawing);
    if (picture) button.append(picture);
    const copy = node("span", "result-text");
    const resultName = node("span", "result-name", item.name);
    copy.append(resultName);
    const context = node("span", "result-meta");
    context.append(gradePill(item.grade));
    const description = state.view === "routes"
      ? item.length + (item.length === 1 ? " step" : " steps") + " · " + item.id.slice(0, 8)
      : number.format(item.route_count) + (item.route_count === 1 ? " route" : " routes");
    context.append(dataset.sources[item.source] + " · " + description);
    copy.append(context);
    button.append(copy);
    button.addEventListener("click", () => {
      state.selection = id;
      history.replaceState(null, "", urlFor(state.view, id));
      for (const row of host.querySelectorAll(".result")) row.setAttribute("aria-current", String(row === button));
      renderDetail();
      if (matchMedia("(max-width: 690px)").matches) detail.focus();
    });
    host.append(button);
  }
  const pages = Math.ceil(matches.length / pageSize);
  byId("result-count").textContent = number.format(matches.length) + (state.view === "routes" ? " routes" : " reactions");
  byId("page-label").textContent = "Page " + (state.page + 1) + " of " + number.format(pages);
  byId("previous").disabled = state.page === 0;
  byId("next").disabled = state.page + 1 >= pages;
  byId("pager").hidden = !pages;
}

function filter(preferred = null) {
  const source = byId("source").value;
  const identity = byId("identity").value;
  const terms = byId("query").value.trim().toLowerCase().split(/\s+/).filter(Boolean);
  const rows = dataset[state.view];
  matches = rows.map((_, id) => id).filter(id => {
    const item = rows[id];
    return (!state.grade || item.grade === state.grade)
      && (!source || item.source === source)
      && (!state.reactionFilter || state.reactionFilter.has(id))
      && (state.view !== "routes" || !identity || item.match === identity)
      && terms.every(term => searchIndex[state.view][id].includes(term));
  });
  const sort = byId("sort").value;
  if (sort === "quality") matches.sort((a, b) => grades.indexOf(rows[a].grade) - grades.indexOf(rows[b].grade));
  if (sort === "complexity") matches.sort((a, b) => (rows[b].length || rows[b].route_count) - (rows[a].length || rows[a].route_count));
  const preferredIndex = matches.indexOf(preferred);
  state.selection = preferredIndex < 0 ? (matches[0] ?? null) : preferred;
  state.page = preferredIndex < 0 ? 0 : Math.floor(preferredIndex / pageSize);
  renderQuality();
  renderResults();
  renderDetail();
}

function resetFilters() {
  state.grade = "";
  state.reactionFilter = null;
  for (const id of ["query", "source", "identity"]) byId(id).value = "";
  byId("sort").value = "default";
}

function configureView(view) {
  state.view = view;
  byId("identity-filter").hidden = view !== "routes";
  byId("sort").options[2].text = view === "routes" ? "Most steps" : "Most route appearances";
  byId("query").placeholder = view === "routes" ? "Ligand, InChIKey, DOI or protein" : "Source ID, ligand or DOI";
  for (const button of document.querySelectorAll(".view-button")) {
    button.setAttribute("aria-pressed", String(button.dataset.view === view));
  }
}

function clearHash() {
  history.replaceState(null, "", location.pathname + location.search);
}

async function navigateHash() {
  const hash = new URLSearchParams(location.hash.slice(1));
  if (hash.has("uses")) {
    const id = dataset.reactions.findIndex(item => item.id === hash.get("uses"));
    if (id >= 0) {
      resetFilters();
      configureView("routes");
      const item = await load("reaction", id);
      if (location.hash.slice(1) !== "uses=" + item.id) return;
      state.reactionFilter = new Set(item.routes);
      filter();
      return;
    }
  }
  for (const view of ["routes", "reactions"]) {
    if (!hash.has(keyOf(view))) continue;
    const id = dataset[view].findIndex(item => item.id === hash.get(keyOf(view)));
    if (id < 0) continue;
    resetFilters();
    configureView(view);
    filter(id);
    return;
  }
  filter();
}

const total = Object.values(dataset.counts.distinct_reactions).reduce((a, b) => a + b, 0);
const routeTotal = dataset.routes.length;
byId("coverage").textContent = number.format(total) + " source reactions across " + number.format(routeTotal)
  + " routes · reported chemistry and reconstructed candidates";
for (const [value, label] of Object.entries(dataset.sources)) byId("source").add(new Option(label, value));
for (const button of document.querySelectorAll(".view-button")) {
  button.addEventListener("click", () => {
    clearHash();
    resetFilters();
    configureView(button.dataset.view);
    filter();
  });
}
byId("reset").addEventListener("click", () => { clearHash(); resetFilters(); filter(); });
for (const id of ["source", "identity", "sort"]) byId(id).addEventListener("change", () => filter());
let searchTimer;
byId("query").addEventListener("input", () => {
  clearTimeout(searchTimer);
  searchTimer = setTimeout(filter, 120);
});
byId("previous").addEventListener("click", () => { state.page--; renderResults(); });
byId("next").addEventListener("click", () => { state.page++; renderResults(); });
window.addEventListener("hashchange", navigateHash);
navigateHash();
