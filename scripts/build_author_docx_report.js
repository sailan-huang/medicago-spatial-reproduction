const fs = require("fs");
const path = require("path");
const {
  AlignmentType,
  BorderStyle,
  Document,
  ExternalHyperlink,
  Footer,
  Header,
  HeadingLevel,
  ImageRun,
  LevelFormat,
  PageBreak,
  PageNumber,
  Packer,
  Paragraph,
  ShadingType,
  Table,
  TableCell,
  TableRow,
  TextRun,
  WidthType,
} = require("docx");

const ROOT = path.resolve(__dirname, "..");
const REPORT_MD = path.join(ROOT, "docs", "author_reproduction_report.md");
const SUMMARY_PATH = path.join(
  ROOT,
  "author_pipeline",
  "results",
  "tables",
  "run_summary.json",
);
const ASSET_DIR = path.join(ROOT, "build", "author_docx_assets");
const OUTPUT = path.join(ROOT, "docs", "author_reproduction_report_final.docx");
const CONTENT_WIDTH = 9026;
const FONT_SET = {
  ascii: "Arial",
  hAnsi: "Arial",
  eastAsia: "Microsoft YaHei",
  cs: "Arial",
};
const summary = JSON.parse(fs.readFileSync(SUMMARY_PATH, "utf8"));
const lines = fs.readFileSync(REPORT_MD, "utf8").split(/\r?\n/);
const tableBorder = { style: BorderStyle.SINGLE, size: 1, color: "C9D2DC" };
const tableBorders = {
  top: tableBorder,
  bottom: tableBorder,
  left: tableBorder,
  right: tableBorder,
};

function inlineRuns(text, size = 21) {
  const cleaned = text
    .replace(/\[([^\]]+)\]\(([^)]+)\)/g, "$1")
    .replace(/\*\*/g, "")
    .replace(/\*([^*]+)\*/g, "$1");
  return cleaned
    .split(/(`[^`]+`)/g)
    .filter(Boolean)
    .map(
      (part) =>
        new TextRun(
          part.startsWith("`") && part.endsWith("`")
            ? {
                text: part.slice(1, -1),
                font: "Consolas",
                size: Math.max(14, size - 3),
                color: "9E2A2B",
              }
            : { text: part, size },
        ),
    );
}

function pngDimensions(file) {
  const buffer = fs.readFileSync(file);
  if (buffer.toString("ascii", 1, 4) !== "PNG") {
    throw new Error(`Not a PNG file: ${file}`);
  }
  return {
    width: buffer.readUInt32BE(16),
    height: buffer.readUInt32BE(20),
  };
}

function figureParagraph(stem, title) {
  const imagePath = path.join(ASSET_DIR, `${stem}.png`);
  if (!fs.existsSync(imagePath)) {
    throw new Error(`Missing DOCX preview image: ${imagePath}`);
  }
  const dimensions = pngDimensions(imagePath);
  let width = 590;
  let height = Math.round((width * dimensions.height) / dimensions.width);
  if (height > 500) {
    height = 500;
    width = Math.round((height * dimensions.width) / dimensions.height);
  }
  return new Paragraph({
    alignment: AlignmentType.CENTER,
    keepNext: true,
    spacing: { before: 170, after: 70 },
    children: [
      new ImageRun({
        type: "png",
        data: fs.readFileSync(imagePath),
        transformation: { width, height },
        altText: {
          title,
          description: title,
          name: stem,
        },
      }),
    ],
  });
}

function tableWidths(columnCount) {
  let ratios;
  if (columnCount === 2) ratios = [0.28, 0.72];
  else if (columnCount === 3) ratios = [0.18, 0.24, 0.58];
  else if (columnCount === 4) ratios = [0.2, 0.31, 0.28, 0.21];
  else if (columnCount === 6) ratios = [0.2, 0.2, 0.15, 0.23, 0.11, 0.11];
  else ratios = Array(columnCount).fill(1 / columnCount);
  const widths = ratios.map((ratio) => Math.floor(CONTENT_WIDTH * ratio));
  widths[widths.length - 1] += CONTENT_WIDTH - widths.reduce((a, b) => a + b, 0);
  return widths;
}

function tableFromRows(rows) {
  const columnCount = Math.max(...rows.map((row) => row.length));
  const widths = tableWidths(columnCount);
  return new Table({
    width: { size: CONTENT_WIDTH, type: WidthType.DXA },
    columnWidths: widths,
    rows: rows.map(
      (row, rowIndex) =>
        new TableRow({
          tableHeader: rowIndex === 0,
          children: widths.map(
            (width, columnIndex) =>
              new TableCell({
                borders: tableBorders,
                width: { size: width, type: WidthType.DXA },
                margins: { top: 70, bottom: 70, left: 85, right: 85 },
                shading:
                  rowIndex === 0
                    ? { fill: "D9EAF7", type: ShadingType.CLEAR }
                    : undefined,
                verticalAlign: "center",
                children: [
                  new Paragraph({
                    spacing: { after: 0, line: 230 },
                    children: [
                      new TextRun({
                        text: (row[columnIndex] || "").replace(/\*\*/g, ""),
                        bold: rowIndex === 0,
                        size: 15,
                        font: FONT_SET,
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

function parseReport() {
  const children = [];
  let paragraphBuffer = [];
  let captionBuffer = [];
  const pageBreakSections = new Set([
    "1. 文献在研究什么",
    "3. 本次复现实际做了什么",
    "4. 为什么图片与原文献不完全一样",
    "5. 是否使用了论文提到的 GitHub 代码",
    "6. 能复现到什么程度",
    "7. 无法严格重跑的分析",
    "8. 正确性与质量检查",
    "9. 结论",
    "附录：运行与文件",
  ]);
  const flushParagraph = () => {
    if (!paragraphBuffer.length) return;
    children.push(
      new Paragraph({
        alignment: AlignmentType.JUSTIFIED,
        spacing: { after: 110, line: 285 },
        children: inlineRuns(paragraphBuffer.join(" ")),
      }),
    );
    paragraphBuffer = [];
  };
  const flushCaption = () => {
    if (!captionBuffer.length) return;
    children.push(
      new Paragraph({
        style: "Caption",
        alignment: AlignmentType.CENTER,
        spacing: { before: 35, after: 170, line: 245 },
        children: inlineRuns(captionBuffer.join(" "), 18),
      }),
    );
    captionBuffer = [];
  };
  const flushAll = () => {
    flushParagraph();
    flushCaption();
  };

  for (let index = 0; index < lines.length; index += 1) {
    const raw = lines[index].trim();
    if (!raw) {
      flushAll();
      continue;
    }
    if (raw.startsWith("# ")) continue;
    if (raw.startsWith("## ")) {
      flushAll();
      const title = raw.slice(3);
      children.push(
        new Paragraph({
          heading: HeadingLevel.HEADING_1,
          pageBreakBefore: pageBreakSections.has(title),
          children: [new TextRun(title)],
        }),
      );
      continue;
    }
    if (raw.startsWith("### ")) {
      flushAll();
      children.push(
        new Paragraph({
          heading: HeadingLevel.HEADING_2,
          children: [new TextRun(raw.slice(4))],
        }),
      );
      continue;
    }
    const figureMatch = raw.match(
      /^!\[([^\]]*)\]\(\.\.\/results\/figures\/full_reproduction\/([^/()]+)\.pdf\)$/,
    );
    if (figureMatch) {
      flushAll();
      children.push(figureParagraph(figureMatch[2], figureMatch[1]));
      continue;
    }
    if (raw.startsWith("|")) {
      flushAll();
      const tableRows = [];
      while (index < lines.length && lines[index].trim().startsWith("|")) {
        const row = lines[index]
          .trim()
          .replace(/^\||\|$/g, "")
          .split("|")
          .map((cell) => cell.trim());
        if (!row.every((cell) => /^:?-{3,}:?$/.test(cell))) tableRows.push(row);
        index += 1;
      }
      index -= 1;
      children.push(tableFromRows(tableRows));
      children.push(new Paragraph({ spacing: { after: 110 } }));
      continue;
    }
    const quoteMatch = raw.match(/^> (.+)$/);
    if (quoteMatch) {
      flushAll();
      children.push(
        new Paragraph({
          indent: { left: 280, right: 280 },
          spacing: { before: 80, after: 140, line: 280 },
          shading: { fill: "EEF4F8", type: ShadingType.CLEAR },
          children: [
            new TextRun({
              text: quoteMatch[1],
              italics: true,
              bold: true,
              size: 20,
              font: FONT_SET,
            }),
          ],
        }),
      );
      continue;
    }
    const bulletMatch = raw.match(/^- (.+)$/);
    if (bulletMatch) {
      flushAll();
      children.push(
        new Paragraph({
          numbering: { reference: "bullets", level: 0 },
          spacing: { after: 65, line: 270 },
          children: inlineRuns(bulletMatch[1]),
        }),
      );
      continue;
    }
    if (/^图\s+\d/.test(raw)) {
      flushParagraph();
      captionBuffer.push(raw);
      continue;
    }
    if (captionBuffer.length) captionBuffer.push(raw);
    else paragraphBuffer.push(raw);
  }
  flushAll();
  return children;
}

const titlePage = [
  new Paragraph({
    alignment: AlignmentType.CENTER,
    spacing: { before: 1100, after: 260 },
    children: [
      new TextRun({
        text: "苜蓿根瘤空间转录组",
        bold: true,
        size: 42,
        color: "17365D",
        font: FONT_SET,
      }),
    ],
  }),
  new Paragraph({
    alignment: AlignmentType.CENTER,
    spacing: { after: 280 },
    children: [
      new TextRun({
        text: "作者代码导向的多阶段复现",
        bold: true,
        size: 33,
        color: "17365D",
        font: FONT_SET,
      }),
    ],
  }),
  new Paragraph({
    alignment: AlignmentType.CENTER,
    spacing: { after: 500 },
    children: [
      new TextRun({
        text: "Spatiotemporal co-transcriptomics in Medicago nodules",
        italics: true,
        size: 22,
        color: "555555",
      }),
    ],
  }),
  new Paragraph({
    alignment: AlignmentType.CENTER,
    spacing: { after: 90 },
    children: [new TextRun({ text: "作者：Sailan Huang", size: 22 })],
  }),
  new Paragraph({
    alignment: AlignmentType.CENTER,
    spacing: { after: 90 },
    children: [new TextRun({ text: "日期：2026年12月3日", size: 22 })],
  }),
  new Paragraph({
    alignment: AlignmentType.CENTER,
    spacing: { after: 90 },
    children: [
      new ExternalHyperlink({
        link: "https://github.com/sailan-huang/medicago-spatial-reproduction",
        children: [
          new TextRun({
            text: "github.com/sailan-huang/medicago-spatial-reproduction",
            color: "2F75B5",
            underline: {},
            size: 19,
          }),
        ],
      }),
    ],
  }),
  new Paragraph({
    alignment: AlignmentType.CENTER,
    spacing: { before: 420 },
    children: [
      new TextRun({
        text: `公开数据 ${summary.integration.cells.toLocaleString("en-US")} bins · ${summary.integration.clusters} 个重建簇 · ${summary.figures.length} 张 PDF 结果图`,
        color: "666666",
        size: 18,
      }),
    ],
  }),
  new Paragraph({ children: [new PageBreak()] }),
];

const document = new Document({
  creator: "Sailan Huang",
  title: "苜蓿根瘤空间转录组作者代码导向复现报告",
  subject: "Cell 2026 Medicago spatial transcriptomics reproduction",
  description:
    "Multi-section computational reproduction with author-code lineage, validation and explicit wet-lab boundaries.",
  styles: {
    default: {
      document: {
        run: { font: FONT_SET, size: 21, color: "222222" },
        paragraph: { spacing: { line: 285 } },
      },
    },
    paragraphStyles: [
      {
        id: "Heading1",
        name: "Heading 1",
        basedOn: "Normal",
        next: "Normal",
        quickFormat: true,
        run: { size: 30, bold: true, color: "17365D", font: FONT_SET },
        paragraph: {
          spacing: { before: 300, after: 150 },
          outlineLevel: 0,
          keepNext: true,
        },
      },
      {
        id: "Heading2",
        name: "Heading 2",
        basedOn: "Normal",
        next: "Normal",
        quickFormat: true,
        run: { size: 25, bold: true, color: "2F5597", font: FONT_SET },
        paragraph: {
          spacing: { before: 220, after: 95 },
          outlineLevel: 1,
          keepNext: true,
        },
      },
      {
        id: "Caption",
        name: "Caption",
        basedOn: "Normal",
        next: "Normal",
        quickFormat: true,
        run: { size: 18, italics: true, color: "555555", font: FONT_SET },
        paragraph: { spacing: { after: 120 } },
      },
    ],
  },
  numbering: {
    config: [
      {
        reference: "bullets",
        levels: [
          {
            level: 0,
            format: LevelFormat.BULLET,
            text: "•",
            alignment: AlignmentType.LEFT,
            style: { paragraph: { indent: { left: 590, hanging: 300 } } },
          },
        ],
      },
    ],
  },
  sections: [
    {
      properties: {
        page: {
          size: { width: 11906, height: 16838 },
          margin: { top: 1250, right: 1440, bottom: 1250, left: 1440 },
        },
      },
      headers: {
        default: new Header({
          children: [
            new Paragraph({
              alignment: AlignmentType.RIGHT,
              border: {
                bottom: {
                  style: BorderStyle.SINGLE,
                  size: 4,
                  color: "B4C6E7",
                  space: 4,
                },
              },
              children: [
                new TextRun({
                  text: "DCS｜苜蓿根瘤空间转录组复现",
                  size: 17,
                  color: "666666",
                  font: FONT_SET,
                }),
              ],
            }),
          ],
        }),
      },
      footers: {
        default: new Footer({
          children: [
            new Paragraph({
              alignment: AlignmentType.CENTER,
              children: [
                new TextRun({
                  text: "第 ",
                  size: 17,
                  color: "666666",
                  font: FONT_SET,
                }),
                new TextRun({
                  children: [PageNumber.CURRENT],
                  size: 17,
                  color: "666666",
                }),
                new TextRun({
                  text: " 页",
                  size: 17,
                  color: "666666",
                  font: FONT_SET,
                }),
              ],
            }),
          ],
        }),
      },
      children: [...titlePage, ...parseReport()],
    },
  ],
});

Packer.toBuffer(document).then((buffer) => {
  fs.writeFileSync(OUTPUT, buffer);
  console.log(OUTPUT);
});
