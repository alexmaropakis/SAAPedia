// 3D protein structures (3Dmol.js), shared by the home and SAAP pages.

// Read a color defined in css/style.css, e.g. cssColor("--color-protein")
function cssColor(name) {
  return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
}

// Draw `pdbText` in the element with id `elementId`, marking residue numbers
// in `sites` with the substitution color. Returns the 3Dmol viewer.
function drawProtein(elementId, pdbText, sites, { sphereSize = 1.3, rainbow = false, spinSpeed = 0 } = {}) {
  const viewer = $3Dmol.createViewer(elementId, { backgroundColor: "white" });
  viewer.addModel(pdbText, "pdb");

  const siteColor = cssColor("--color-substitution");
  viewer.setStyle({}, { cartoon: { color: rainbow ? "spectrum" : cssColor("--color-protein") } });

  // Substitution sites: colored ribbon plus a ball on each alpha carbon
  const selection = { resi: sites };
  viewer.setStyle(selection, { cartoon: { color: siteColor } });
  viewer.addStyle({ ...selection, atom: "CA" }, { sphere: { color: siteColor, radius: sphereSize } });

  fitWhileSpinning(viewer, document.getElementById(elementId), sphereSize);
  viewer.render();
  if (spinSpeed > 0) viewer.spin("y", spinSpeed);
  return viewer;
}

// Zoom so the protein fills `box` without being clipped at any point in
// its spin about the y axis: fit its height and the circle it sweeps in x-z.
function fitWhileSpinning(viewer, box, padding) {
  const atoms = viewer.getModel().selectedAtoms({});

  // Bounding-box center, which is where zoomTo() centers the view
  const min = { x: Infinity, y: Infinity, z: Infinity };
  const max = { x: -Infinity, y: -Infinity, z: -Infinity };
  for (const a of atoms) {
    for (const k of ["x", "y", "z"]) {
      min[k] = Math.min(min[k], a[k]);
      max[k] = Math.max(max[k], a[k]);
    }
  }
  const c = { x: (min.x + max.x) / 2, y: (min.y + max.y) / 2, z: (min.z + max.z) / 2 };

  let sphere = 0, sweep = 0, height = 0;
  for (const a of atoms) {
    const dx = a.x - c.x, dy = a.y - c.y, dz = a.z - c.z;
    sphere = Math.max(sphere, Math.hypot(dx, dy, dz));  // what zoomTo() fits
    sweep  = Math.max(sweep, Math.hypot(dx, dz));       // half-width while spinning
    height = Math.max(height, Math.abs(dy));            // half-height
  }
  sweep += padding;
  height += padding;

  // After zoomTo(), the visible half-height equals `sphere`
  const aspect = box.clientWidth / box.clientHeight;
  const perspectiveMargin = 0.96;   // near parts appear up to ~3% larger (20° FOV)
  const zoom = Math.min(sphere / height, (sphere * aspect) / sweep) * perspectiveMargin;

  viewer.zoomTo();
  viewer.zoom(zoom);
}
