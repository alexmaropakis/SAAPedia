// About page sidebar: one link per <section>, highlighting the one in view.

const sidebar = document.getElementById("doc-sidebar");
const sections = document.querySelectorAll(".doc-content section[id]");

for (const section of sections) {
  const link = document.createElement("a");
  link.href = "#" + section.id;
  link.textContent = section.querySelector("h2").textContent;
  sidebar.appendChild(link);
}

// Current section: the last one whose top is in the upper 30% of the window
function highlightCurrentSection() {
  let current = sections[0];
  for (const section of sections) {
    if (section.getBoundingClientRect().top < window.innerHeight * 0.3) current = section;
  }
  // Short final sections never reach that line, so count the bottom of the page
  if (window.innerHeight + window.scrollY >= document.body.scrollHeight - 2) {
    current = sections[sections.length - 1];
  }
  for (const link of sidebar.querySelectorAll("a")) {
    link.classList.toggle("active", link.getAttribute("href") === "#" + current.id);
  }
}

window.addEventListener("scroll", highlightCurrentSection);
highlightCurrentSection();
