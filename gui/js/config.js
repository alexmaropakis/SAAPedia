// Home page settings: the featured protein and how the 3D viewer draws it.

window.SAAPEDIA_CONFIG = {
  featuredProtein: {
    gene: "ALB",
    name: "Albumin",
    accession: "P02768",

    // AlphaFold model (https://alphafold.ebi.ac.uk), stored locally
    structureFile: "assets/structures/AF-P02768-F1.pdb",
    structureId: "AF-P02768-F1",

    // Substituted residue positions (UniProt numbering), copied from
    // backend/saap.db until the backend can supply them
    sites: [
      66, 70, 71, 76, 84, 86, 91, 93, 98, 102, 106, 125, 134, 137, 147, 148,
      149, 151, 152, 153, 157, 158, 164, 177, 179, 188, 190, 193, 206, 256,
      266, 271, 289, 293, 303, 321, 322, 327, 335, 368, 376, 384, 390, 391,
      392, 404, 407, 408, 411, 412, 416, 418, 443, 444, 445, 446, 484, 501,
      504, 516, 520, 534, 537, 538, 570, 574, 580, 590,
    ],
  },

  viewer: {
    // Colors are set in css/style.css (--color-protein, --color-substitution)
    useRainbow: true,         // true: rainbow ribbon instead of --color-protein
    siteSphereSize: 1.3,       // radius of the ball on each site (Å)
    spinSpeed: 0.4,            // 0 turns spinning off
  },
};
