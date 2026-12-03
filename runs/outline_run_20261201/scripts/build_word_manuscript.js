const fs = require("node:fs");
const path = require("node:path");
const {
  AlignmentType,
  BorderStyle,
  Document,
  ImageRun,
  LevelFormat,
  Packer,
  PageBreak,
  Paragraph,
  Table,
  TableCell,
  TableRow,
  TextRun,
  VerticalAlign,
  WidthType,
} = require("docx");

const ROOT = path.resolve(__dirname, "..");
const MARKDOWN = path.join(ROOT, "manuscript_source.md");
const OUTPUT = path.resolve(ROOT, "..", "..", "paper1_word_manuscript.docx");
const FONT = "Times New Roman";
const BODY_SIZE = 24;
const CAPTION_SIZE = 20;
const TABLE_SIZE = 18;

function pngSize(file) {
  const buffer = fs.readFileSync(file);
  return {
    width: buffer.readUInt32BE(16),
    height: buffer.readUInt32BE(20),
  };
}

function cleanInline(text) {
  return text
    .replace(/`([^`]+)`/g, "$1")
    .replace(/\*\*([^*]+)\*\*/g, "$1")
    .trim();
}

function textRuns(text, defaults = {}) {
  const parts = text.split(/(\*\*[^*]+\*\*)/g).filter(Boolean);
  return parts.map((part) => {
    const bold = part.startsWith("**") && part.endsWith("**");
    const value = bold ? part.slice(2, -2) : part.replace(/`/g, "");
    return new TextRun({
      text: value,
      font: FONT,
      size: defaults.size || BODY_SIZE,
      bold: bold || defaults.bold || false,
      italics: defaults.italics || false,
      color: defaults.color || "000000",
    });
  });
}

function titleParagraph(text) {
  return new Paragraph({
    alignment: AlignmentType.CENTER,
    spacing: { before: 0, after: 240, line: 360 },
    keepNext: true,
    children: [
      new TextRun({
        text: cleanInline(text),
        font: FONT,
        size: 36,
        bold: true,
      }),
    ],
  });
}

function heading1(text) {
  return new Paragraph({
    spacing: { before: 300, after: 120, line: 360 },
    keepNext: true,
    children: [
      new TextRun({
        text: cleanInline(text),
        font: FONT,
        size: 28,
        bold: true,
      }),
    ],
  });
}

function heading2(text) {
  return new Paragraph({
    spacing: { before: 220, after: 100, line: 360 },
    keepNext: true,
    children: [
      new TextRun({
        text: cleanInline(text),
        font: FONT,
        size: 24,
        bold: true,
      }),
    ],
  });
}

function bodyParagraph(text, options = {}) {
  return new Paragraph({
    alignment: AlignmentType.JUSTIFIED,
    spacing: {
      before: options.before || 0,
      after: options.after ?? 120,
      line: options.line || 360,
    },
    indent: options.noIndent ? undefined : { firstLine: 720 },
    keepNext: options.keepNext || false,
    children: textRuns(text, options),
  });
}

function captionParagraph(label, text) {
  return new Paragraph({
    alignment: AlignmentType.LEFT,
    spacing: { before: 60, after: 180, line: 240 },
    children: [
      new TextRun({
        text: `${label}. `,
        font: FONT,
        size: CAPTION_SIZE,
        bold: true,
      }),
      ...textRuns(text, { size: CAPTION_SIZE }),
    ],
  });
}

function tableParagraph(text, bold = false, align = AlignmentType.LEFT, keepNext = false) {
  return new Paragraph({
    alignment: align,
    spacing: { before: 0, after: 0, line: 240 },
    keepNext,
    children: [
      new TextRun({
        text: cleanInline(text),
        font: FONT,
        size: TABLE_SIZE,
        bold,
      }),
    ],
  });
}

function tableFromRows(rows) {
  const columns = Math.max(...rows.map((row) => row.length));
  const cellWidth = Math.floor(9360 / columns);
  const none = { style: BorderStyle.NONE, size: 0, color: "FFFFFF" };
  const line = { style: BorderStyle.SINGLE, size: 8, color: "000000" };
  const headerBottom = { style: BorderStyle.SINGLE, size: 6, color: "000000" };

  return new Table({
    width: { size: 9360, type: WidthType.DXA },
    columnWidths: Array(columns).fill(cellWidth),
    borders: {
      top: line,
      bottom: line,
      left: none,
      right: none,
      insideHorizontal: none,
      insideVertical: none,
    },
    rows: rows.map(
      (row, rowIndex) =>
        new TableRow({
          tableHeader: rowIndex === 0,
          cantSplit: true,
          children: Array.from({ length: columns }, (_, columnIndex) => {
            const value = row[columnIndex] || "";
            return new TableCell({
              width: { size: cellWidth, type: WidthType.DXA },
              verticalAlign: VerticalAlign.CENTER,
              margins: { top: 70, bottom: 70, left: 70, right: 70 },
              borders:
                rowIndex === 0
                  ? { top: line, bottom: headerBottom, left: none, right: none }
                  : rowIndex === rows.length - 1
                    ? { top: none, bottom: line, left: none, right: none }
                    : { top: none, bottom: none, left: none, right: none },
              children: [
                tableParagraph(
                  value,
                  rowIndex === 0,
                  columnIndex === 0 ? AlignmentType.LEFT : AlignmentType.CENTER,
                  rowIndex < rows.length - 1,
                ),
              ],
            });
          }),
        }),
    ),
  });
}

function parseTable(lines) {
  const rows = [];
  for (const line of lines) {
    if (/^\|[\s:|-]+\|$/.test(line.trim())) continue;
    const row = line
      .trim()
      .replace(/^\|/, "")
      .replace(/\|$/, "")
      .split("|")
      .map((cell) => cell.trim());
    if (row.length) rows.push(row);
  }
  return rows;
}

const markdown = fs.readFileSync(MARKDOWN, "utf8");
const lines = markdown.split(/\r?\n/);

let title = "Cross-Cohort Reproducibility of Mitochondrial Senescence-Related Transcriptional Signatures in Intervertebral Disc Degeneration";
const figureSpecs = new Map();
const tableSpecs = new Map();
let inFigureLegends = false;
for (let i = 0; i < lines.length; i += 1) {
  if (lines[i].startsWith("title:")) {
    title = lines[i].slice(6).trim().replace(/^["']|["']$/g, "");
  }
  if (lines[i] === "## Figure Legends") {
    inFigureLegends = true;
    continue;
  }
  if (inFigureLegends && lines[i] === "## 6. Declarations") {
    inFigureLegends = false;
  }
  if (!inFigureLegends) continue;

  const imageMatch = lines[i].match(/^!\[[^\]]*\]\(([^)]+)\)$/);
  if (!imageMatch) continue;
  let captionLine = "";
  for (let j = i + 1; j < lines.length; j += 1) {
    if (lines[j].trim()) {
      captionLine = lines[j].trim();
      break;
    }
  }
  const captionMatch = captionLine.match(/^\*\*Figure\s+(\d+)\.\s+(.*)\*\*\s*(.*)$/);
  if (!captionMatch) continue;
  const number = Number(captionMatch[1]);
  figureSpecs.set(number, {
    file: path.resolve(path.dirname(MARKDOWN), imageMatch[1]),
    label: `Figure ${number}`,
    title: captionMatch[2],
    text: captionMatch[3],
  });
}

let inTables = false;
for (let i = 0; i < lines.length; i += 1) {
  if (lines[i].trim() === "## Tables") {
    inTables = true;
    continue;
  }
  if (inTables && lines[i].trim() === "## Figure Legends") {
    inTables = false;
  }
  if (!inTables) continue;

  const tableHeading = lines[i].match(/^###\s+Table\s+(\d+)\.\s+(.*)$/);
  if (!tableHeading) continue;
  const number = Number(tableHeading[1]);
  const title = tableHeading[2].trim();
  const rows = [];
  const notes = [];
  let j = i + 1;
  let seenTable = false;
  while (j < lines.length && !lines[j].startsWith("### ") && !lines[j].startsWith("## ")) {
    const line = lines[j].trim();
    if (line.startsWith("|")) {
      seenTable = true;
      if (!/^\|[\s:|-]+\|$/.test(line)) {
        rows.push(
          line
            .replace(/^\|/, "")
            .replace(/\|$/, "")
            .split("|")
            .map((cell) => cell.trim()),
        );
      }
    } else if (seenTable && line) {
      notes.push(line);
    }
    j += 1;
  }
  tableSpecs.set(number, { label: `Table ${number}`, title, rows, notes });
  i = j - 1;
}

function figureParagraphs(number) {
  const spec = figureSpecs.get(number);
  if (!spec) return [];
  const dimensions = pngSize(spec.file);
  const width = 624;
  const height = Math.round((width * dimensions.height) / dimensions.width);
  return [
    new Paragraph({
      alignment: AlignmentType.CENTER,
      spacing: { before: 180, after: 80 },
      keepNext: true,
      children: [
        new ImageRun({
          data: fs.readFileSync(spec.file),
          type: "png",
          transformation: { width, height },
        }),
      ],
    }),
    captionParagraph(spec.label, `${spec.title} ${spec.text}`),
  ];
}

function tableParagraphs(number) {
  const spec = tableSpecs.get(number);
  if (!spec || !spec.rows.length) return [];
  return [
    tableFromRows(spec.rows),
    captionParagraph(spec.label, `${spec.title} ${spec.notes.join(" ")}`.trim()),
  ];
}

const figureAnchors = new Map([
  ["### 2.2 Gene-set construction", ["table:1", "figure:1"]],
  [
    "### 3.2 Only SOD2 met the primary differential-expression threshold",
    ["table:2", "figure:2", "figure:3"],
  ],
  [
    "### 3.3 Internal performance was not preserved under donor-aware validation",
    ["figure:4", "table:3"],
  ],
  ["### 3.4 Cross-cohort effect directions were inconsistent", ["figure:5"]],
  [
    "### 3.6 Immune-cell estimates did not survive multiple-testing correction",
    ["figure:6"],
  ],
  [
    "### 3.7 Single-cell data did not localize a stable M/S difference to NP cells",
    ["figure:7", "table:4"],
  ],
  ["### 3.8 Virtual SOD2 perturbation prioritized redox and matrix programs", ["figure:8"]],
  [
    "### 3.9 Network knockout and docking analyses were exploratory and not target-specific",
    ["figure:9"],
  ],
  ["### 3.10 eQTLGen models were present but insufficient for formal MR", ["table:5"]],
]);

const children = [];
let inYaml = false;
let yamlEnded = false;
let skipFigures = false;
let skipTables = false;
let i = 0;

while (i < lines.length) {
  let line = lines[i];
  if (i === 0 && line.trim() === "---") {
    inYaml = true;
    i += 1;
    continue;
  }
  if (inYaml) {
    if (line.trim() === "---" && i > 0) {
      inYaml = false;
      yamlEnded = true;
    }
    i += 1;
    continue;
  }
  if (!yamlEnded) {
    i += 1;
    continue;
  }
  if (!children.length) {
    children.push(titleParagraph(title));
  }

  if (line.trim() === "## Figure Legends") {
    skipFigures = true;
    skipTables = false;
    i += 1;
    continue;
  }
  if (skipFigures && line.trim() === "## 6. Declarations") {
    skipFigures = false;
  }
  if (skipFigures) {
    i += 1;
    continue;
  }

  if (line.trim() === "## Tables") {
    skipTables = true;
    i += 1;
    continue;
  }
  if (skipTables && line.trim() === "## Figure Legends") {
    skipTables = false;
  }
  if (skipTables) {
    i += 1;
    continue;
  }

  if (line.startsWith("![")) {
    i += 1;
    continue;
  }

  if (!line.trim()) {
    i += 1;
    continue;
  }
  if (line === "# " + title) {
    i += 1;
    continue;
  }
  if (line.startsWith("## ")) {
    children.push(heading1(line.slice(3).trim()));
    if (figureAnchors.has(line.trim())) {
      for (const item of figureAnchors.get(line.trim())) {
        if (item.startsWith("figure:")) {
          children.push(...figureParagraphs(Number(item.split(":")[1])));
        } else if (item.startsWith("table:")) {
          children.push(...tableParagraphs(Number(item.split(":")[1])));
        }
      }
    }
    i += 1;
    continue;
  }
  if (line.startsWith("### ")) {
    children.push(heading2(line.slice(4).trim()));
    if (figureAnchors.has(line.trim())) {
      for (const item of figureAnchors.get(line.trim())) {
        if (item.startsWith("figure:")) {
          children.push(...figureParagraphs(Number(item.split(":")[1])));
        } else if (item.startsWith("table:")) {
          children.push(...tableParagraphs(Number(item.split(":")[1])));
        }
      }
    }
    i += 1;
    continue;
  }
  if (line.startsWith("|")) {
    const tableLines = [];
    while (i < lines.length && lines[i].startsWith("|")) {
      tableLines.push(lines[i]);
      i += 1;
    }
    children.push(tableFromRows(parseTable(tableLines)));
    continue;
  }
  if (/^\d+\.\s+/.test(line)) {
    children.push(
      new Paragraph({
        alignment: AlignmentType.LEFT,
        spacing: { before: 0, after: 80, line: 300 },
        keepLines: true,
        indent: { left: 360, hanging: 360 },
        children: textRuns(line, { size: 21 }),
      }),
    );
    i += 1;
    continue;
  }
  if (line.startsWith("- ")) {
    children.push(
      new Paragraph({
        numbering: { reference: "bullet-list", level: 0 },
        spacing: { before: 0, after: 50, line: 300 },
        children: textRuns(line.slice(2).trim()),
      }),
    );
    i += 1;
    continue;
  }

  const isAbstractLabel = /^\*\*(Background|Methods|Results|Conclusions):\*\*/i.test(line);
  const isKeywords = line.startsWith("**Keywords:**");
  const isAuthors = line.startsWith("**Authors:**") || line.startsWith("**Affiliations:**") || line.startsWith("**Corresponding author:**");
  children.push(
    bodyParagraph(line, {
      noIndent: isAbstractLabel || isKeywords || isAuthors,
      after: isAuthors ? 40 : 120,
    }),
  );
  i += 1;
}

if (!children.length) {
  throw new Error("No manuscript content was parsed.");
}

const doc = new Document({
  coreProperties: {
    title,
    subject: "Original research manuscript",
    author: "",
    creator: "paper1",
  },
  numbering: {
    config: [
      {
        reference: "bullet-list",
        levels: [
          {
            level: 0,
            format: LevelFormat.BULLET,
            text: "•",
            alignment: AlignmentType.LEFT,
            style: {
              paragraph: { indent: { left: 720, hanging: 360 } },
              run: { font: FONT, size: BODY_SIZE },
            },
          },
        ],
      },
    ],
  },
  sections: [
    {
      properties: {
        page: {
          size: { width: 12240, height: 15840 },
          margin: {
            top: 1440,
            right: 1440,
            bottom: 1440,
            left: 1440,
            header: 0,
            footer: 0,
            gutter: 0,
          },
        },
      },
      children,
    },
  ],
});

Packer.toBuffer(doc).then((buffer) => {
  fs.writeFileSync(OUTPUT, buffer);
  console.log(`Wrote ${OUTPUT} (${buffer.length} bytes)`);
});
