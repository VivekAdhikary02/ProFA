# Changelog

## 1.3.0 (December 2026)

### Calculations
- The isoelectric point now uses the Bjellqvist pKa scale (Bjellqvist et al., Electrophoresis 1993 and 1994), the scale used by ExPASy ProtParam, instead of a fixed set of textbook pKa values. The pKa of each chain's N-terminal group depends on its first residue and that of its C-terminal group on its last residue. For single chains the result agrees with the Biopython implementation of the Bjellqvist method to within 0.0001 pH units. Multi-chain structures are still handled chain by chain.

## 1.2.0 (December 2026)

### Licensing
- ProFA is released under the MIT License (`LICENSE` file), and the source code is public at https://github.com/VivekAdhikary02/ProFA.

### Calculations
- Residue classes now follow the five R-group classes of Lehninger Principles of Biochemistry (Nelson, Cox & Hoskins, 8th edition, 2021): nonpolar aliphatic (G, A, P, V, L, I, M), aromatic (F, Y, W), polar uncharged (S, T, C, N, Q), positively charged (K, R, H) and negatively charged (D, E). This replaces the earlier hydrophobic / charged / polar / unclassified grouping: charged residues are split by sign, and Gly, Pro and Cys are no longer left unclassified. The five classes are mutually exclusive and cover all 20 standard amino acids; any non-standard residue is shown separately.

## 1.1.0 (December 2026)

### Calculations
- Residue classes are now mutually exclusive and cover all residues: hydrophobic (A, I, L, M, F, W, Y, V), charged (R, K, H, E, D), polar (N, Q, S, T) and unclassified (G, P, C, and non-standard residues). Previously Tyr was counted as both hydrophobic and polar, and His as polar.
- Molecular weight is the sum of per-chain molecular weights (one water lost per peptide bond within each chain), instead of treating all chains as one concatenated polypeptide.
- The isoelectric point includes the N- and C-terminus of every chain; bisection tolerance tightened to 0.0001 pH units.
- Only the first model of a multi-model file (e.g. NMR ensemble) is analysed; previously coordinates from all models were mixed.
- Cα atoms for bond angles and distances are taken only from standard residues of protein chains (shared selection routine); hetero groups with an atom named CA (e.g. calcium ions) are excluded.
- Convex-hull surface area uses the atom-count approximation whenever a hull cannot be built, including when fewer than four atoms are present (previously returned 0).
- Per-chain distance summary now reports median, range and quartiles in addition to count, mean, SD, minimum and maximum.
- First and last residue numbers are the lowest and highest observed residue numbers.

### Input and export
- Blank occupancy or B-factor fields are accepted (previously rejected as invalid); files without ATOM records are rejected.
- HEADER lines of exactly 66 characters now yield the structure ID.
- HETATM PDB exports reuse the original record lines, preserving the exact PDB column layout; previously records with a blank occupancy were written with zero coordinates.
- Chain and HETATM exports use the first model only and carry a ProFA REMARK 999 line.

### Interface
- Application renamed to ProFA; version shown at the bottom of the results page.
- "HETATOM" corrected to "HETATM" throughout.
- "Convex-Hull Surface Area (Å²)" label (unit character fixed); unused molecular-volume metric removed.
- All result tables render with centred headers and values, readable column names and consistent numbering; table font matches the rest of the interface.
- Balanced metric layouts; residue-class table with the residues in each class; notice when a multi-model file is uploaded; "Resolution" shows N/A when not reported.
- "Analyze New Structure" fully resets the session.
- Clearer text throughout (same font and alignment): black instead of grey text, bold metric and widget labels, larger metric values, body text and table text, and stronger table lines.
- New tutorial page (pages/Tutorial.py), opened in a new tab from the "How to use ProFA" button at the top right.
- Dark-mode switch at the top right of both pages; the choice is kept in the session and in the page address (?theme=dark).
- One browser tab for the tool and one for the tutorial: "How to use ProFA" reuses the tutorial tab, and "Back to ProFA" closes it and returns to the tool tab (taking over its light/dark choice).
- Contact section (corresponding author) at the bottom of the tutorial page.

### Repository
- Removed unused modules (export_utils.py, visualization.py) and unused placeholder calculations (simplified secondary structure, Ramachandran, contacts, instability index, half-life, disorder prediction).
- Removed unused dependencies (matplotlib, reportlab); all other locked versions unchanged.
- Updated README and project metadata.
