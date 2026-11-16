/* Review page. Data comes from site/data, written by src/review_site.py. */

const JUDGMENTS = [
  ["matches", "This matches what I saw"],
  ["bigger", "The fire was bigger than this"],
  ["includes", "This includes ground that did not burn"],
  ["wrong", "This is in the wrong place"],
  ["unsure", "I can't tell from the map"],
];

const TOPO = "https://basemap.nationalmap.gov/arcgis/rest/services/USGSTopo/MapServer/tile/{z}/{y}/{x}";

const state = {
  places: [],
  cache: {},
  place: null,
  selected: null,
  heat: false,
  snapped: false,
  severity: false,
  picture: null,
  reviews: loadReviews(),
};

const SEVERITY_RANGE = {
  "Very light": "under 0.10",
  Light: "0.10 to 0.27",
  Moderate: "0.27 to 0.44",
  High: "0.44 to 0.66",
  "Very high": "over 0.66",
};

const map = new maplibregl.Map({
  container: "map",
  style: {
    version: 8,
    sources: {
      topo: {
        type: "raster",
        tiles: [TOPO],
        tileSize: 256,
        maxzoom: 16,
        attribution: "USGS The National Map",
      },
    },
    layers: [
      { id: "topo", type: "raster", source: "topo" },
    ],
  },
  center: [-98, 38],
  zoom: 3.5,
});

map.addControl(new maplibregl.NavigationControl({ showCompass: false }), "top-right");
map.addControl(new maplibregl.ScaleControl({ unit: "imperial", maxWidth: 120 }), "bottom-right");

map.on("style.load", () => {
  for (const [id, empty] of [
    ["burn", emptyCollection()],
    ["snapped", emptyCollection()],
    ["heat", emptyCollection()],
    ["search", emptyCollection()],
    ["points", emptyCollection()],
    ["severity", emptyCollection()],
  ]) {
    map.addSource(id, { type: "geojson", data: empty });
  }
  map.addLayer({
    id: "search-line",
    type: "line",
    source: "search",
    paint: { "line-color": "#444", "line-width": 1.4, "line-dasharray": [2, 1.5] },
  });
  map.addLayer({
    id: "snapped-line",
    type: "line",
    source: "snapped",
    layout: { visibility: "none" },
    paint: { "line-color": "#1d4e89", "line-width": 2, "line-dasharray": [1.2, 1] },
  });
  map.addLayer({
    id: "burn-fill",
    type: "fill",
    source: "burn",
    paint: { "fill-color": "#d86b2a", "fill-opacity": 0.4 },
  });
  map.addLayer({
    id: "severity-fill",
    type: "fill",
    source: "severity",
    layout: { visibility: "none" },
    paint: { "fill-color": ["get", "color"], "fill-opacity": 0.55 },
  });
  map.addLayer({
    id: "burn-line",
    type: "line",
    source: "burn",
    paint: { "line-color": "#7a3412", "line-width": 2 },
  });
  map.addLayer({
    id: "heat-dots",
    type: "circle",
    source: "heat",
    layout: { visibility: "none" },
    paint: {
      "circle-radius": 6,
      "circle-color": "#d62728",
      "circle-stroke-color": "#fff",
      "circle-stroke-width": 1.5,
    },
  });
  map.addLayer({
    id: "points",
    type: "circle",
    source: "points",
    paint: {
      "circle-radius": ["case", ["==", ["get", "key"], ""], 6, 7],
      "circle-color": "#ffffff",
      "circle-stroke-color": "#111",
      "circle-stroke-width": 2,
    },
  });
  map.on("click", "points", (event) => {
    const key = event.features && event.features[0] && event.features[0].properties.key;
    if (key) selectBurn(key);
  });
  map.on("mouseenter", "points", () => { map.getCanvas().style.cursor = "pointer"; });
  map.on("mouseleave", "points", () => { map.getCanvas().style.cursor = ""; });
  if (state.place) {
    setData();
    applySelection();
    applyPicture();
    if (state.selected) fitSelected();
    else fitPlace();
  }
});

map.on("error", (event) => {
  const box = document.getElementById("map-error");
  if (!box || box.dataset.shown) return;
  const message = event && event.error && event.error.message;
  if (message && /failed|tile|ajax|fetch/i.test(message)) {
    box.hidden = false;
    box.dataset.shown = "1";
    box.textContent = "The base map did not load. Check the network connection and reload.";
  }
});

document.getElementById("tab-map").addEventListener("click", () => showTab("map"));
document.getElementById("tab-methods").addEventListener("click", () => showTab("methods"));
document.getElementById("methods-toc").addEventListener("click", (event) => {
  const link = event.target.closest("a");
  if (!link) return;
  event.preventDefault();
  const id = link.hash.split("/")[1];
  showTab("methods", `#methods/${id}`);
  markSection(id);
  const section = document.getElementById(id);
  if (section) section.scrollIntoView({ behavior: "smooth", block: "start" });
});
watchMethods();
document.getElementById("opacity").addEventListener("input", (event) => {
  const value = Number(event.target.value);
  if (map.getLayer("burn-fill")) map.setPaintProperty("burn-fill", "fill-opacity", value);
  if (map.getLayer("severity-fill")) map.setPaintProperty("severity-fill", "fill-opacity", value);
});
document.getElementById("show-severity").addEventListener("change", (event) => {
  state.severity = event.target.checked;
  applyToggles();
});
document.getElementById("show-heat").addEventListener("change", (event) => {
  state.heat = event.target.checked;
  applyToggles();
  if (state.selected) fitSelected();
});
document.getElementById("show-snap").addEventListener("change", (event) => {
  state.snapped = event.target.checked;
  applyToggles();
  if (state.selected) fitSelected();
});
document.getElementById("download").addEventListener("click", downloadNotes);

if (location.protocol === "file:") {
  const box = document.getElementById("map-error");
  box.hidden = false;
  box.textContent = "Open this page from a local web server so the maps can load. From the project folder: python3 -m http.server";
}

start();

async function start() {
  try {
    const response = await fetch("data/places.json");
    if (!response.ok) throw new Error(String(response.status));
    state.places = await response.json();
  } catch (error) {
    document.getElementById("progress").textContent = "The burn list did not load.";
    return;
  }
  renderPlaces();
  renderPackets();
  const hash = location.hash.replace(/^#/, "");
  const onMethods = hash === "methods" || hash.startsWith("methods/");
  if (onMethods) {
    const section = hash.split("/")[1];
    showTab("methods", section ? `#methods/${section}` : "#methods");
    if (section) requestAnimationFrame(() => document.getElementById(section)?.scrollIntoView());
  }
  const [placeId, burnKey] = onMethods ? [] : hash.split("/").filter(Boolean);
  const place = state.places.find((item) => item.id === placeId) || state.places[0];
  if (place) await openPlace(place.id, burnKey || null);
}

function showTab(name, hash) {
  document.getElementById("view-map").hidden = name !== "map";
  document.getElementById("view-methods").hidden = name !== "methods";
  document.getElementById("tab-map").setAttribute("aria-selected", String(name === "map"));
  document.getElementById("tab-methods").setAttribute("aria-selected", String(name === "methods"));
  if (name === "methods") {
    history.replaceState(null, "", hash || "#methods");
    return;
  }
  if (state.place) {
    const hash = state.selected ? `#${state.place.id}/${state.selected}` : `#${state.place.id}`;
    history.replaceState(null, "", hash);
  }
  requestAnimationFrame(() => {
    map.resize();
    if (!state.place) return;
    if (state.selected) fitSelected();
    else fitPlace();
  });
}

function renderPlaces() {
  const box = document.getElementById("places");
  box.innerHTML = "";
  for (const place of state.places) {
    const button = document.createElement("button");
    button.type = "button";
    button.textContent = place.name;
    button.dataset.id = place.id;
    button.addEventListener("click", () => openPlace(place.id, null));
    box.appendChild(button);
  }
}

function renderPackets() {
  const box = document.getElementById("packets");
  box.innerHTML = "";
  for (const place of state.places) {
    const link = document.createElement("a");
    link.href = place.summary_pdf;
    link.textContent = `${place.name} map packet`;
    box.appendChild(link);
  }
}

async function openPlace(id, burnKey) {
  const meta = state.places.find((item) => item.id === id);
  if (!meta) return;
  if (!state.cache[id]) {
    const response = await fetch(meta.file);
    if (!response.ok) throw new Error(meta.file);
    state.cache[id] = await response.json();
  }
  state.place = state.cache[id];
  state.selected = burnKey && state.place.burns.some((burn) => burn.key === burnKey) ? burnKey : null;
  for (const button of document.querySelectorAll("#places button")) {
    button.setAttribute("aria-pressed", String(button.dataset.id === id));
  }
  const note = document.getElementById("list-note");
  note.hidden = !state.place.list_note;
  note.textContent = state.place.list_note || "";
  const heatControl = document.getElementById("heat-control");
  heatControl.hidden = !state.place.heat;
  if (!state.place.heat) {
    state.heat = false;
    document.getElementById("show-heat").checked = false;
  }
  setData();
  renderList();
  renderDetail();
  renderPictures();
  renderLegend();
  updateLayerNote();
  if (map.getSource("burn")) {
    applySelection();
    applyPicture();
    if (state.selected) fitSelected();
    else fitPlace();
  }
  const hash = state.selected ? `#${id}/${state.selected}` : `#${id}`;
  if (!location.hash.startsWith("#methods")) history.replaceState(null, "", hash);
}

function setData() {
  if (!map.getSource("burn") || !state.place) return;
  for (const name of ["burn", "snapped", "heat", "search", "points", "severity"]) {
    map.getSource(name).setData(state.place.layers[name] || emptyCollection());
  }
}

function renderList() {
  const panel = document.getElementById("panel");
  const top = panel.scrollTop;
  const place = state.place;
  const reviewed = place.burns.filter((burn) => isReviewed(place.id, burn.key)).length;
  document.getElementById("progress").textContent = `Reviewed ${reviewed} of ${place.burns.length}`;
  const list = document.getElementById("burn-list");
  list.innerHTML = "";
  for (const burn of place.burns) {
    const button = document.createElement("button");
    button.type = "button";
    button.className = "burn";
    button.setAttribute("aria-pressed", String(burn.key === state.selected));
    const acres = burn.mapped_label
      ? `About ${burn.reported_label} acres reported · about ${burn.mapped_label} where the trees changed`
      : `About ${burn.reported_label} acres reported · little or no change on the map`;
    const meta = [burn.show_date ? burn.date_label : "", burn.burn_type, acres].filter(Boolean).join(" · ");
    const done = isReviewed(place.id, burn.key) ? '<span class="done">Reviewed</span>' : "";
    button.innerHTML = `<span class="title"></span><span class="meta"></span><span class="chip ${burn.status_id}"></span>${done}`;
    button.querySelector(".title").textContent = burn.title;
    button.querySelector(".meta").textContent = meta;
    button.querySelector(".chip").textContent = burn.status;
    button.addEventListener("click", () => selectBurn(burn.key));
    list.appendChild(button);
  }
  panel.scrollTop = top;
}

function renderDetail() {
  const box = document.getElementById("detail");
  const burn = currentBurn();
  if (!burn) {
    box.innerHTML = "<p class=\"story\">Choose a burn. The color is where the trees changed. Roads, creeks, and names stay on the base map.</p>";
    return;
  }
  const review = getReview(state.place.id, burn.key);
  box.innerHTML = "";
  const back = document.createElement("button");
  back.type = "button";
  back.className = "all";
  back.textContent = "Show every burn";
  back.addEventListener("click", () => selectBurn(null));
  const heading = document.createElement("h2");
  heading.textContent = burn.title;
  const chip = document.createElement("span");
  chip.className = `chip ${burn.status_id}`;
  chip.textContent = burn.status;
  const story = document.createElement("p");
  story.className = "story";
  story.textContent = burn.story;
  const reviewBox = document.createElement("div");
  reviewBox.className = "review";
  const label = document.createElement("p");
  label.textContent = "Your review";
  reviewBox.appendChild(label);
  for (const [id, text] of JUDGMENTS) {
    const button = document.createElement("button");
    button.type = "button";
    button.className = "judgment";
    button.textContent = text;
    button.setAttribute("aria-pressed", String(review.judgment === text));
    button.addEventListener("click", () => {
      const current = getReview(state.place.id, burn.key);
      current.judgment = current.judgment === text ? "" : text;
      saveReview(state.place.id, burn.key, current);
      renderList();
      renderDetail();
    });
    reviewBox.appendChild(button);
  }
  const note = document.createElement("textarea");
  note.placeholder = "Stopped at the creek west of the road";
  note.value = review.note || "";
  note.setAttribute("aria-label", "Note");
  note.addEventListener("input", () => {
    const current = getReview(state.place.id, burn.key);
    current.note = note.value;
    saveReview(state.place.id, burn.key, current);
    renderList();
  });
  const packet = document.createElement("a");
  packet.className = "packet";
  packet.href = burn.pdf;
  packet.textContent = "Open this burn's map packet";
  box.append(back, heading, chip, story, reviewBox, note, packet);
}

function renderLegend() {
  const box = document.getElementById("legend");
  box.innerHTML = "";
  const burn = currentBurn();
  if (!burn) return;
  const rows = [];
  if (state.severity && burn.severity && burn.severity.length) {
    for (const item of burn.severity) {
      const range = SEVERITY_RANGE[item.label];
      const band = range ? `${item.label} (${range})` : item.label;
      rows.push({ kind: "sev", text: `${band}: about ${item.acres} acres`, color: item.color });
    }
  } else {
    rows.push({ kind: "burn", text: "Where the trees changed" });
  }
  rows.push({ kind: "circle", text: "Area we searched" }, { kind: "point", text: "Recorded point" });
  if (state.snapped) rows.push({ kind: "snap", text: "Line pulled out to roads and ridges" });
  if (state.heat) rows.push({ kind: "heat", text: "Where heat was seen" });
  for (const row of rows) {
    const line = document.createElement("div");
    const swatch = document.createElement("i");
    swatch.className = `swatch ${row.kind}`;
    if (row.color) swatch.style.background = row.color;
    const text = document.createElement("span");
    text.textContent = row.text;
    line.append(swatch, text);
    box.appendChild(line);
  }
}

function updateLayerNote() {
  const note = document.getElementById("layer-note");
  const burn = currentBurn();
  if (!burn) {
    note.textContent = "";
    return;
  }
  if (state.heat && state.place.heat && !burn.heat_in && !burn.heat_near) {
    note.textContent = "No heat was seen near this burn.";
    return;
  }
  if (state.heat && state.place.heat && burn.heat_near && !burn.heat_in) {
    note.textContent = "Heat was seen near this burn, outside the circle we searched. The marks are not the edge of the burn.";
    return;
  }
  if (state.severity && !(burn.severity && burn.severity.length)) {
    note.textContent = "How strong the change looks was not saved for this burn.";
    return;
  }
  note.textContent = "";
}

function selectBurn(key) {
  state.selected = key;
  if (!location.hash.startsWith("#methods")) {
    history.replaceState(null, "", key ? `#${state.place.id}/${key}` : `#${state.place.id}`);
  }
  renderList();
  renderDetail();
  renderPictures();
  renderLegend();
  updateLayerNote();
  applySelection();
  applyPicture();
  if (key) fitSelected();
  else fitPlace();
}

function applySelection() {
  if (!map.getLayer("burn-fill")) return;
  const key = state.selected || "__none__";
  for (const id of ["burn-fill", "severity-fill", "burn-line", "search-line", "snapped-line", "heat-dots"]) {
    map.setFilter(id, ["==", ["get", "key"], key]);
  }
  map.setPaintProperty("points", "circle-radius", [
    "case", ["==", ["get", "key"], state.selected || "__none__"], 9, 6,
  ]);
  map.setPaintProperty("points", "circle-stroke-width", [
    "case", ["==", ["get", "key"], state.selected || "__none__"], 3, 2,
  ]);
  applyToggles();
  placeCrew();
}

function applyToggles() {
  if (!map.getLayer("heat-dots")) return;
  const show = (id, on) => map.setLayoutProperty(id, "visibility", on ? "visible" : "none");
  show("heat-dots", state.heat);
  show("snapped-line", state.snapped);
  show("burn-fill", !state.severity);
  show("severity-fill", state.severity);
  renderLegend();
  updateLayerNote();
}

function renderPictures() {
  const wrap = document.getElementById("pictures");
  const box = document.getElementById("picture-list");
  const burn = currentBurn();
  const pictures = burn && burn.pictures ? burn.pictures : [];
  wrap.hidden = pictures.length === 0;
  box.innerHTML = "";
  if (state.picture && !pictures.some((item) => item.id === state.picture)) state.picture = null;
  for (const item of pictures) {
    const label = document.createElement("label");
    label.className = "check";
    const input = document.createElement("input");
    input.type = "checkbox";
    input.checked = state.picture === item.id;
    input.addEventListener("change", () => {
      state.picture = input.checked ? item.id : null;
      renderPictures();
      applyPicture();
    });
    const text = document.createElement("span");
    text.textContent = item.when ? `${item.label} · ${item.when}` : item.label;
    label.append(input, text);
    box.appendChild(label);
  }
}

function applyPicture() {
  if (!map.getLayer("search-line")) return;
  const burn = currentBurn();
  const pictures = burn && burn.pictures ? burn.pictures : [];
  const picture = pictures.find((item) => item.id === state.picture);
  if (!picture) {
    if (map.getLayer("picture")) map.setLayoutProperty("picture", "visibility", "none");
    return;
  }
  const image = { url: picture.src, coordinates: picture.coordinates };
  if (map.getSource("picture")) {
    map.getSource("picture").updateImage(image);
    map.setLayoutProperty("picture", "visibility", "visible");
  } else {
    map.addSource("picture", { type: "image", ...image });
    map.addLayer({ id: "picture", type: "raster", source: "picture" }, "search-line");
  }
}

function fitPlace() {
  const points = state.place && state.place.layers.points;
  if (!points || !points.features.length) return;
  const bounds = new maplibregl.LngLatBounds();
  for (const feature of points.features) bounds.extend(feature.geometry.coordinates);
  map.fitBounds(bounds, { padding: 80, maxZoom: 12, duration: 0 });
}

function fitSelected() {
  const burn = currentBurn();
  if (!burn) return;
  const [southwest, northeast] = padBox(burn.bounds, 0.45);
  const bounds = new maplibregl.LngLatBounds(southwest, northeast);
  if (state.heat) extendLayer(bounds, "heat", burn.key);
  if (state.snapped) extendLayer(bounds, "snapped", burn.key);
  map.fitBounds(bounds, { padding: 56, maxZoom: 15, duration: 0 });
}

function extendLayer(bounds, name, key) {
  const layer = state.place.layers[name];
  for (const feature of layer.features) {
    if (feature.properties.key !== key) continue;
    walk(feature.geometry.coordinates, (coord) => bounds.extend(coord));
  }
}

function walk(coords, fn) {
  if (typeof coords[0] === "number") fn(coords);
  else coords.forEach((part) => walk(part, fn));
}

function padBox(box, fraction) {
  const dx = (box[2] - box[0]) * fraction;
  const dy = (box[3] - box[1]) * fraction;
  return [[box[0] - dx, box[1] - dy], [box[2] + dx, box[3] + dy]];
}

const CREW = ["👩‍🚒", "👩‍🪚", "🛻", "🪓", "💧", "🔥"];
let crewMarkers = [];

function placeCrew() {
  for (const marker of crewMarkers) marker.remove();
  crewMarkers = [];
  const burn = currentBurn();
  const features = state.place && state.place.layers.burn && state.place.layers.burn.features;
  if (!burn || !features) return;
  const feature = features.find((item) => item.properties.key === burn.key);
  const ring = feature && outerRing(feature.geometry);
  if (!ring) return;
  let center = ringCentroid(ring);
  if (!insideRing(center[0], center[1], ring)) {
    const point = (state.place.layers.points.features || []).find((item) => item.properties.key === burn.key);
    if (point) center = point.geometry.coordinates.slice();
  }
  CREW.forEach((emoji, index) => {
    const spot = spotInside(ring, center, index / (CREW.length - 1));
    const el = document.createElement("div");
    el.className = "crew-mark";
    el.textContent = emoji;
    el.setAttribute("aria-hidden", "true");
    crewMarkers.push(new maplibregl.Marker({ element: el, anchor: "center" }).setLngLat(spot).addTo(map));
  });
}

function outerRing(geometry) {
  if (!geometry) return null;
  if (geometry.type === "Polygon") return geometry.coordinates[0];
  if (geometry.type !== "MultiPolygon") return null;
  let best = null;
  for (const polygon of geometry.coordinates) {
    if (!best || polygon[0].length > best.length) best = polygon[0];
  }
  return best;
}

function ringCentroid(ring) {
  let x = 0;
  let y = 0;
  let area = 0;
  for (let i = 0; i < ring.length - 1; i++) {
    const [x1, y1] = ring[i];
    const [x2, y2] = ring[i + 1];
    const cross = x1 * y2 - x2 * y1;
    area += cross;
    x += (x1 + x2) * cross;
    y += (y1 + y2) * cross;
  }
  if (Math.abs(area) < 1e-12) {
    return [
      ring.reduce((sum, coord) => sum + coord[0], 0) / ring.length,
      ring.reduce((sum, coord) => sum + coord[1], 0) / ring.length,
    ];
  }
  return [x / (3 * area), y / (3 * area)];
}

function spotInside(ring, center, t) {
  let minX = Infinity;
  let maxX = -Infinity;
  let minY = Infinity;
  let maxY = -Infinity;
  for (const [x, y] of ring) {
    minX = Math.min(minX, x);
    maxX = Math.max(maxX, x);
    minY = Math.min(minY, y);
    maxY = Math.max(maxY, y);
  }
  const lng = minX + (maxX - minX) * (0.16 + t * 0.68);
  let best = null;
  let bestDist = Infinity;
  for (let i = 1; i < 28; i++) {
    const lat = minY + (maxY - minY) * (i / 28);
    if (!insideRing(lng, lat, ring)) continue;
    const dist = Math.abs(lat - center[1]) + (i % 2) * (maxY - minY) * 0.04;
    if (dist < bestDist) {
      bestDist = dist;
      best = [lng, lat];
    }
  }
  return best || center;
}

function insideRing(lng, lat, ring) {
  let inside = false;
  for (let i = 0, j = ring.length - 1; i < ring.length; j = i++) {
    const [xi, yi] = ring[i];
    const [xj, yj] = ring[j];
    if ((yi > lat) !== (yj > lat) && lng < ((xj - xi) * (lat - yi)) / (yj - yi + 0) + xi) inside = !inside;
  }
  return inside;
}

function watchMethods() {
  const root = document.querySelector(".methods-scroll");
  const links = [...document.querySelectorAll("#methods-toc a")];
  const observer = new IntersectionObserver((entries) => {
    const visible = entries
      .filter((entry) => entry.isIntersecting)
      .sort((a, b) => a.boundingClientRect.top - b.boundingClientRect.top)[0];
    if (visible) markSection(visible.target.id);
  }, { root, rootMargin: "0px 0px -65% 0px", threshold: 0 });
  for (const link of links) {
    const section = document.getElementById(link.hash.split("/")[1]);
    if (section) observer.observe(section);
  }
  const current = location.hash.split("/")[1];
  if (current) markSection(current);
}

function markSection(id) {
  for (const link of document.querySelectorAll("#methods-toc a")) {
    if (link.hash.endsWith(`/${id}`)) link.setAttribute("aria-current", "true");
    else link.removeAttribute("aria-current");
  }
}

function currentBurn() {
  if (!state.place || !state.selected) return null;
  return state.place.burns.find((burn) => burn.key === state.selected) || null;
}

function reviewId(placeId, key) {
  return `${placeId}|${key}`;
}

function getReview(placeId, key) {
  return state.reviews[reviewId(placeId, key)] || { judgment: "", note: "" };
}

function saveReview(placeId, key, review) {
  state.reviews[reviewId(placeId, key)] = review;
  try {
    localStorage.setItem("map-rx-fires-review", JSON.stringify(state.reviews));
  } catch (error) {
    /* private browsing can block storage; the download still works */
  }
}

function loadReviews() {
  try {
    return JSON.parse(localStorage.getItem("map-rx-fires-review") || "{}");
  } catch (error) {
    return {};
  }
}

function isReviewed(placeId, key) {
  const review = getReview(placeId, key);
  return Boolean(review.judgment || (review.note && review.note.trim()));
}

async function downloadNotes() {
  for (const meta of state.places) {
    if (!state.cache[meta.id]) {
      const response = await fetch(meta.file);
      state.cache[meta.id] = await response.json();
    }
  }
  const rows = [["Place", "Unit", "Date", "Judgment", "Note"]];
  for (const meta of state.places) {
    for (const burn of state.cache[meta.id].burns) {
      const review = getReview(meta.id, burn.key);
      rows.push([meta.name, burn.title, burn.date_label, review.judgment || "", review.note || ""]);
    }
  }
  const csv = rows.map((row) => row.map(csvCell).join(",")).join("\n");
  const blob = new Blob([csv], { type: "text/csv" });
  const link = document.createElement("a");
  link.href = URL.createObjectURL(blob);
  link.download = "burn-review.csv";
  link.click();
  URL.revokeObjectURL(link.href);
}

function csvCell(value) {
  const text = String(value ?? "");
  return /[",\n]/.test(text) ? `"${text.replaceAll('"', '""')}"` : text;
}

function emptyCollection() {
  return { type: "FeatureCollection", features: [] };
}
