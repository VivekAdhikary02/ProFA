"""
ProFA tutorial page: what the tool does, how to use it and how to read the results.
Opened in a single tutorial tab from the "How to use ProFA" button on the main page.
"""

import streamlit as st

from src.theme import BASE_FONT_CSS, HIDE_STREAMLIT_CHROME_CSS, back_to_tool_button, is_dark_mode, page_css, top_bar

st.set_page_config(
    page_title="ProFA Tutorial",
    page_icon="📖",
    layout="wide",
    initial_sidebar_state="collapsed"
)

dark = is_dark_mode()
st.markdown(
    f"<style>{BASE_FONT_CSS}{HIDE_STREAMLIT_CHROME_CSS}{page_css(dark)}</style>",
    unsafe_allow_html=True
)

# Top right: back to the tool tab and dark-mode switch
top_bar(dark, page_kind="tutorial")

st.markdown("""
<div style="text-align: center;">
    <h1>ProFA Tutorial</h1>
    <p><strong>How to analyse a protein structure with ProFA, step by step</strong></p>
</div>
""", unsafe_allow_html=True)


st.markdown("""
## What ProFA does

ProFA reads one protein structure file in PDB format and, with a single click, reports on one page:

- basic structure information (identifier, method, resolution, chains, residues and atoms);
- the radius of gyration and the convex-hull surface area;
- Cα–Cα–Cα virtual bond angles;
- Cα–Cα distances within each chain;
- the amino acid sequence of each chain;
- amino acid composition, residue classes, molecular weight and isoelectric point;
- all HETATM records (ligands, ions, water).

Every table can be downloaded. No installation or programming is needed.

---

## Step 1 — Prepare your file

- ProFA accepts files in the **legacy PDB format** (`.pdb`). mmCIF files (`.cif`) are not accepted.
- **From the RCSB PDB:** open the entry page (for example `https://www.rcsb.org/structure/1J7W`), click **Download Files** and choose **PDB Format**. Some very large entries are distributed only in mmCIF and cannot be used.
- Your own models (for example from homology modelling or simulations) can be used if they follow the standard PDB column layout.
- If a file contains several models (for example an NMR ensemble), **only the first model is analysed**, and the results page tells you so.

## Step 2 — Upload the file

1. Drag the file onto the upload box, or click **Browse files**.
2. If the file passes, a short preview appears: structure identifier, number of chains, total residues and number of HETATM records. If it fails, the error message names the lines that caused the problem.

## Step 3 — Choose the water option and run

1. **Include HOH (water) atoms in HETATM analysis**: leave this ticked to list water molecules in the HETATM section, or untick it to hide them there. This option affects only the HETATM section.
2. Click **Run Complete Analysis**. All sections are calculated together and shown on one page.

## Step 4 — Read the results

| Section | What it shows |
|---|---|
| **Basic Structure Information** | Structure ID, resolution, number of chains, residues and atoms, experimental method; a table of chains with their length and first and last residue numbers |
| **Geometric Analysis** | Radius of gyration (Å) and convex-hull surface area (Å²) |
| **Bond Angle Analysis** | Summary statistics, a table of all angles (in an expandable box, with CSV download) and the ten smallest angles |
| **Alpha Carbon Pairwise Distance Analysis** | Overall distance statistics, a distance matrix for each chain (expandable, with CSV and Excel downloads) and a summary table per chain |
| **Sequence Analysis** | The one-letter sequence of each protein chain |
| **Physicochemical Properties** | Amino acid composition (table and bar chart); the five residue classes of Lehninger *Principles of Biochemistry* (nonpolar aliphatic, aromatic, polar uncharged, positively charged, negatively charged); molecular weight and isoelectric point |
| **HETATM Analysis** | Number of HETATM atoms, molecules and chains, a preview of the first 100 records, a summary by molecule type and export buttons |

## Step 5 — Download what you need

| Download | Where to find it | Format |
|---|---|---|
| All bond angles | Bond Angle Analysis → View All Calculated Bond Angles | CSV |
| Distance matrix of a chain | Alpha Carbon Pairwise Distance Analysis → open a chain | CSV or Excel |
| Sequence of one chain, or of all chains | Sequence Analysis | FASTA |
| Coordinates of one chain (ATOM records) | Sequence Analysis → open a chain | PDB |
| All HETATM records | HETATM Analysis → Export HETATM Data | CSV or PDB |
| HETATM records of one chain | HETATM Analysis → Show Chain-wise Downloads | PDB |

The HETATM PDB files contain the original HETATM lines from your file, so they can be opened directly in molecular viewers.

## Step 6 — Analyse another structure

Scroll to the bottom of the results and click **🔄 Analyze New Structure**. This clears the current results and returns to the upload box.

---

## Notes and Limitations

- **Dark mode:** use the **🌙 Dark mode** switch at the top right of the tool or of this page. The tutorial opens in the mode you are using, and returning to the tool keeps the mode you chose here.
- **Chain breaks are not detected.** Residues are taken in order of residue number, so if part of a chain is missing from the file, one angle is calculated across the gap.
- **Water and ligands are included** in the radius of gyration and the convex-hull surface area. The convex-hull area is not a solvent-accessible surface area.
- **The isoelectric point is a theoretical estimate.** It uses the Bjellqvist pKa scale, the same scale as ExPASy ProtParam, and describes the residues present in the file rather than the full-length native protein.
- **Only one model** of a multi-model file is analysed (the first one).
- **Your data stay private.** The uploaded file is kept only for your session; the temporary file created while reading it is deleted immediately afterwards.

## Troubleshooting

| Problem | What to do |
|---|---|
| The file is rejected | Check that it is a `.pdb` file in PDB format, not mmCIF. Download it again from the RCSB PDB using **Download Files → PDB Format**. |
| Resolution shows N/A | Normal for NMR structures and computational models, which have no resolution. |
| A message says the file contains several models | Only model 1 has been analysed. This is expected for NMR ensembles. |
| The page is blank or reset after a long pause | The server may have been idle. Reload the page and upload the file again; nothing from the previous session is kept. |

## Try it with an example

Download **1J7W** from the RCSB PDB in PDB format and upload it. You should see 4 chains, 574 residues and 4,809 atoms; a radius of gyration of 23.68 Å; 566 bond angles with a mean of 95.09°; 40,910 Cα distances; residue classes of 48.4% nonpolar aliphatic, 8.7% aromatic, 17.4% polar uncharged, 16.0% positively charged and 9.4% negatively charged; a molecular weight of 62.20 kDa and an isoelectric point of 7.44; and 418 HETATM atoms (246 water and 172 haem atoms).
""")

st.markdown("---")
st.markdown("""
## Contact

For questions about ProFA, feedback, or to report a problem, please contact:

<p>
<strong>Vivek Adhikary</strong> (developer of ProFA)<br>
E-mail: vivek.adhikary.2002@gmail.com
</p>

<p>
<strong>Dr. Arnold Emerson Isaac</strong> (corresponding author)<br>
School of Bio Sciences and Technology<br>
Vellore Institute of Technology (VIT), Vellore, Tamil Nadu, India<br>
E-mail: iarnoldemerson@vit.ac.in
</p>

ProFA is open-source software released under the MIT License. The source code is available at
<a href="https://github.com/VivekAdhikary02/ProFA" target="_blank">github.com/VivekAdhikary02/ProFA</a>.
""", unsafe_allow_html=True)

st.markdown("---")
_, back_col2, _ = st.columns([2, 1, 2])
with back_col2:
    back_to_tool_button(dark)
