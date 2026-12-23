// Home page: 3D view of the featured protein, and the search box.

const config = window.SAAPEDIA_CONFIG;

async function showFeaturedProtein() {
  const protein = config.featuredProtein;
  const style = config.viewer;
  const caption = document.getElementById("structure-caption");

  const response = await fetch(protein.structureFile);
  if (!response.ok) {
    caption.textContent = "Could not load " + protein.structureFile;
    return;
  }
  drawProtein("structure-viewer", await response.text(), protein.sites, {
    sphereSize: style.siteSphereSize, rainbow: style.useRainbow, spinSpeed: style.spinSpeed,
  });

  caption.innerHTML =
    protein.name + " (" + protein.gene + ", " + protein.structureId + ", " +
    '<span class="substitution">' + protein.sites.length + " Substitution Sites</span>)";
}

showFeaturedProtein();

// Searching opens the Browse page with the query filled in
document.getElementById("search-form").addEventListener("submit", (event) => {
  event.preventDefault();
  const query = document.getElementById("search-input").value.trim();
  location.href = "browse.html" + (query ? "?q=" + encodeURIComponent(query) : "");
});
