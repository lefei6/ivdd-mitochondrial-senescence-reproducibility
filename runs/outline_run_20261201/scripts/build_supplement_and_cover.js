const fs = require("node:fs");
const path = require("node:path");
const {
  AlignmentType,
  BorderStyle,
  Document,
  ImageRun,
  Packer,
  Paragraph,
  Table,
  TableCell,
  TableRow,
  TextRun,
  WidthType,
} = require("docx");

const ROOT = path.resolve(__dirname, "..");
const OUTPUT_DIR = path.resolve(ROOT, "..", "..");
const FONT = "Times New Roman";
const NONE = { style: BorderStyle.NONE, size: 0, color: "FFFFFF" };
const LINE = { style: BorderStyle.SINGLE, size: 8, color: "000000" };

function text(text, options = {}) {
  return new Paragraph({
    alignment: options.alignment || AlignmentType.LEFT,
    spacing: { before: options.before || 0, after: options.after ?? 100, line: options.line || 360 },
    children: [
      new TextRun({
        text,
        font: FONT,
        size: options.size || 24,
        bold: options.bold || false,
      }),
    ],
  });
}

function table(rows, widths) {
  return new Table({
    width: { size: 9360, type: WidthType.DXA },
    columnWidths: widths,
    borders: { top: LINE, bottom: LINE, left: NONE, right: NONE, insideHorizontal: NONE, insideVertical: NONE },
    rows: rows.map((row, rowIndex) =>
      new TableRow({
        tableHeader: rowIndex === 0,
        cantSplit: true,
        children: row.map((value, columnIndex) =>
          new TableCell({
            width: { size: widths[columnIndex], type: WidthType.DXA },
            margins: { top: 70, bottom: 70, left: 70, right: 70 },
            borders:
              rowIndex === 0
                ? { top: LINE, bottom: LINE, left: NONE, right: NONE }
                : rowIndex === rows.length - 1
                  ? { top: NONE, bottom: LINE, left: NONE, right: NONE }
                  : { top: NONE, bottom: NONE, left: NONE, right: NONE },
            children: [
              new Paragraph({
                spacing: { before: 0, after: 0, line: 240 },
                children: [
                  new TextRun({
                    text: value,
                    font: FONT,
                    size: 18,
                    bold: rowIndex === 0,
                  }),
                ],
              }),
            ],
          }),
        ),
      }),
    ),
  });
}

const supplementChildren = [
  text("Supplementary Materials", { alignment: AlignmentType.CENTER, size: 36, bold: true, after: 180 }),
  text(
    "Cross-Cohort Reproducibility of Mitochondrial Senescence-Related Transcriptional Signatures in Intervertebral Disc Degeneration",
    { alignment: AlignmentType.CENTER, bold: true, after: 260 },
  ),
  text("Supplementary Table S1. Data audit, single-cell quality control, and MR readiness.", { bold: true, line: 300 }),
  table(
    [
      ["Item", "Result"],
      ["Cells retained after quality control", "21,401"],
      ["Mild / severe cells", "10,447 / 10,954"],
      ["Leiden clusters", "18"],
      ["Consolidated cell states", "7"],
      ["eQTLGen-derived models present", "13 of 14 candidates"],
      ["Complete SNP-level MR instruments", "0"],
      ["Formal MR analyses", "0"],
    ],
    [4300, 5060],
  ),
  text("", { after: 80 }),
  text("Supplementary Table S2. Gene-set and differential-expression audit.", { bold: true, line: 300 }),
  table(
    [
      ["Analysis", "Genes, n"],
      ["MitoCarta3.0", "1,136"],
      ["CellAge", "865"],
      ["MitoCarta3.0 ∩ CellAge", "48"],
      ["CellAge ∪ GenAge", "1,056"],
      ["MitoCarta3.0 ∩ HAGR", "68"],
      ["Measurable expanded candidates", "64"],
      ["All GSE70362 DEGs", "443"],
      ["MSR-DEGs", "1"],
      ["GSE70362 DEGs, limma sensitivity", "13"],
      ["MSR-DEGs, limma sensitivity", "0"],
    ],
    [6500, 2860],
  ),
  text("", { after: 80 }),
  text("Supplementary Table S3. Immune and single-cell sensitivity results.", { bold: true, line: 300 }),
  table(
    [
      ["Analysis", "Metric", "Result"],
      ["LM22 immune deconvolution", "T follicular helper FDR", "0.131"],
      ["LM22 immune deconvolution", "Resting mast-cell FDR", "0.131"],
      ["LM22 immune deconvolution", "M1 macrophage FDR", "0.522"],
      ["Single-cell NP-like cells", "SOD2 M vs S P", "0.057"],
      ["Single-cell NP-like cells", "SOD2 adjusted P", "0.267"],
      ["Single-cell composition", "NP-like fraction P", "0.467"],
      ["Single-cell composition", "NP-like fraction adjusted P", "0.545"],
    ],
    [2600, 3800, 2960],
  ),
  text("", { after: 80 }),
  text("Supplementary Table S4. Exploratory virtual SOD2 perturbation and drug reprioritization.", { bold: true, line: 300 }),
  table(
    [
      ["Class", "Target / compound", "Predicted or enrichment result"],
      ["Program", "Oxidative stress, knockdown", "−0.11"],
      ["Program", "Oxidative stress, overexpression", "+0.35"],
      ["Program", "Senescence/SASP, knockdown", "−0.15"],
      ["Program", "Senescence/SASP, overexpression", "+0.28"],
      ["Program", "Matrix catabolic, overexpression", "+0.43"],
      ["Compound", "Quercetin", "Adjusted enrichment P=6.34×10⁻²³"],
      ["Compound", "Resveratrol", "Adjusted enrichment P=7.05×10⁻²⁰"],
      ["Compound", "Metformin", "Adjusted enrichment P=7.97×10⁻¹⁴"],
      ["Compound", "Curcumin", "Adjusted enrichment P=1.28×10⁻¹⁰"],
    ],
    [1800, 3500, 4060],
  ),
  text(
    "These virtual perturbation and drug-repurposing results are exploratory and do not establish causal effects, binding, safety, or efficacy.",
    { after: 100, size: 20 },
  ),
  text("Supplementary Table S5. Network perturbation, communication, and docking audit.", { bold: true, line: 300 }),
  table(
    [
      ["Analysis", "Key result", "Status"],
      ["scTenifoldKnk, MTHFD2 knockout", "3 FDR-significant genes: FN1, CTGF, MTHFD2", "Exploratory"],
      ["scTenifoldKnk, SOD2 knockout", "3 FDR-significant genes: FN1, CTGF, SOD2", "Exploratory"],
      ["NP-like/fibroblast-like to myeloid communication", "9 pairs; nominal P=0.128–0.376", "Negative sensitivity"],
      ["CMap class-filtered compounds", "Quercetin, resveratrol, metformin, curcumin", "Exploratory"],
      ["7EHJ docking, curcumin", "−8.778 kcal/mol", "Post-validation ranking"],
      ["7EHJ docking, quercetin", "−8.902 kcal/mol", "Post-validation ranking"],
      ["Native J49 redocking, 7EHJ", "Heavy-atom RMSD 1.89 Å", "Passed <2 Å criterion"],
      ["5TC4 sensitivity, no NAD", "L34 RMSD 2.32 Å", "Failed <2 Å criterion"],
      ["Short molecular dynamics", "No trajectory reported", "Not performed"],
    ],
    [3300, 4300, 1760],
  ),
  text(
    "Docking scores are exploratory rankings. The cofactor-complete 7EHJ receptor included NAD and passed native-ligand redocking; the 5TC4 run without NAD failed validation. The network results reflect shared sensitivity and do not establish target-specific causality.",
    { after: 180, size: 20 },
  ),
  new Paragraph({
    pageBreakBefore: true,
    alignment: AlignmentType.CENTER,
    spacing: { before: 0, after: 100 },
    children: [new TextRun({ text: "Supplementary Figure S1", font: FONT, size: 26, bold: true })],
  }),
  new Paragraph({
    alignment: AlignmentType.CENTER,
    spacing: { before: 0, after: 100 },
    children: [
      new ImageRun({
        data: fs.readFileSync(path.join(ROOT, "figures", "png", "Supplementary_Figure_S1_MR_feasibility.png")),
        type: "png",
        transformation: { width: 624, height: 395 },
      }),
    ],
  }),
  text(
    "Supplementary Figure S1. Conditional Mendelian randomization feasibility audit. Formal MR was not performed because complete SNP-level instruments were unavailable.",
    { after: 100, size: 20 },
  ),
  new Paragraph({
    pageBreakBefore: true,
    alignment: AlignmentType.CENTER,
    spacing: { before: 0, after: 100 },
    children: [new TextRun({ text: "Supplementary Figure S2", font: FONT, size: 26, bold: true })],
  }),
  new Paragraph({
    alignment: AlignmentType.CENTER,
    spacing: { before: 0, after: 100 },
    children: [
      new ImageRun({
        data: fs.readFileSync(path.join(ROOT, "figures", "png", "Supplementary_Figure_S2_MTHFD2_pipeline.png")),
        type: "png",
        transformation: { width: 624, height: 506 },
      }),
    ],
  }),
  text(
    "Supplementary Figure S2. MTHFD2 multi-cohort and exploratory mechanistic analysis. MTHFD2 was not differentially expressed in the two assessable NP cohorts; GSE56081 was unavailable because its reduced matrix did not contain MTHFD2. Single-cell, virtual perturbation, and ligand-receptor analyses were exploratory. Cofactor-complete 7EHJ docking included NAD and J49 redocking passed the <2 Å RMSD criterion; the 5TC4 sensitivity run failed. No short molecular-dynamics trajectory was reported.",
    { after: 100, size: 20 },
  ),
];

const supplement = new Document({
  sections: [
    {
      properties: {
        page: {
          size: { width: 12240, height: 15840 },
          margin: { top: 1440, right: 1440, bottom: 1440, left: 1440, header: 0, footer: 0, gutter: 0 },
        },
      },
      children: supplementChildren,
    },
  ],
});

const coverChildren = [
  text("Cover Letter", { alignment: AlignmentType.CENTER, size: 34, bold: true, after: 260 }),
  text("Dear Editor-in-Chief,", { after: 180 }),
  text(
    "We wish to submit our manuscript entitled “Cross-Cohort Reproducibility of Mitochondrial Senescence-Related Transcriptional Signatures in Intervertebral Disc Degeneration” for consideration as an original research article.",
    { after: 160 },
  ),
  text(
    "This study applies donor-aware nested validation, cross-cohort direction analysis, Harmony-integrated single-cell profiling, exploratory MTHFD2/SOD2 network perturbation, CMap reprioritization, and cofactor-complete docking validation to examine whether mitochondrial senescence genes provide a transportable molecular signature in human nucleus pulposus degeneration.",
    { after: 160 },
  ),
  text(
    "The work reports both positive exploratory signals and the limitations revealed by reproducibility testing. All analyses, aggregate results, editable figures, audit records, and reproduction instructions are publicly available in the linked GitHub repository.",
    { after: 160 },
  ),
  text(
    "This manuscript has not been published elsewhere and is not under consideration by another journal. All authors have approved the submitted version and agree with its submission.",
    { after: 160 },
  ),
  text("Sincerely,", { after: 100 }),
  text("[Corresponding author name, affiliation, and contact information]", { after: 100 }),
];

const cover = new Document({
  sections: [
    {
      properties: {
        page: {
          size: { width: 12240, height: 15840 },
          margin: { top: 1440, right: 1440, bottom: 1440, left: 1440, header: 0, footer: 0, gutter: 0 },
        },
      },
      children: coverChildren,
    },
  ],
});

Promise.all([Packer.toBuffer(supplement), Packer.toBuffer(cover)]).then(([supplementBuffer, coverBuffer]) => {
  fs.writeFileSync(path.join(OUTPUT_DIR, "paper1_supplementary_materials.docx"), supplementBuffer);
  fs.writeFileSync(path.join(OUTPUT_DIR, "paper1_cover_letter.docx"), coverBuffer);
  console.log("Wrote supplementary materials and cover letter.");
});
