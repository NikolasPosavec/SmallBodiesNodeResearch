/*
 * Build the meeting .docx from SUMMARY.md, with the figures embedded.
 *
 * SUMMARY.md is the single source: this converts the small subset of Markdown it
 * uses — "# " title, "## " / "### " headings, paragraphs, "- " bullets (nested by
 * indentation), "1. " numbered items, pipe tables, **bold**, *italic*, `code`,
 * and figure lines "![caption](plots/figX.png)" (image at full text width, caption
 * below). Anything between <!-- docx:skip --> and <!-- /docx:skip --> is left out
 * (repo-only parts such as the file list).
 *
 * Needs the `docx` npm package (v9), which is not part of the repo:
 *     npm install docx@9          (in any folder; then point NODE_PATH at its node_modules)
 *     NODE_PATH=/path/to/node_modules node sweeps/nk_g7r100/build_docx.js
 * Writes sweeps/nk_g7r100/nk_sweep_g7r100.docx
 */

const fs = require("fs");
const path = require("path");
const {
  Document, Packer, Paragraph, TextRun, HeadingLevel, ImageRun, Table, TableRow, TableCell,
  WidthType, AlignmentType, LevelFormat, ShadingType, BorderStyle,
} = require("docx");

const HERE = __dirname;
const SRC = path.join(HERE, "SUMMARY.md");
const OUT = path.join(HERE, "nk_sweep_g7r100.docx");
const TEXT_WIDTH_IN = 6.5;          // US Letter, 1" margins
const TEXT_WIDTH_DXA = 9360;
const FONT = "Arial";

// ---------- inline: **bold**, *italic*, `code` ----------
function runs(text, base = {}) {
  const out = [];
  const re = /(\*\*[^*]+\*\*|\*[^*\s][^*]*\*|`[^`]+`)/g;
  let last = 0, m;
  while ((m = re.exec(text)) !== null) {
    if (m.index > last) out.push(new TextRun({ text: text.slice(last, m.index), ...base }));
    const t = m[0];
    if (t.startsWith("**")) out.push(...runs(t.slice(2, -2), { ...base, bold: true }));
    else if (t.startsWith("`")) out.push(new TextRun({ text: t.slice(1, -1), font: "Courier New", size: 20, ...base }));
    else out.push(...runs(t.slice(1, -1), { ...base, italics: true }));
    last = m.index + t.length;
  }
  if (last < text.length) out.push(new TextRun({ text: text.slice(last), ...base }));
  return out;
}

// ---------- PNG size from the IHDR chunk ----------
function pngSize(file) {
  const b = fs.readFileSync(file);
  return { w: b.readUInt32BE(16), h: b.readUInt32BE(20), data: b };
}

function figure(caption, rel) {
  const file = path.join(HERE, rel);
  const { w, h, data } = pngSize(file);
  const wpx = TEXT_WIDTH_IN * 96;
  return [
    new Paragraph({
      alignment: AlignmentType.CENTER, keepNext: true, spacing: { before: 120, after: 60 },
      children: [new ImageRun({ type: "png", data, transformation: { width: wpx, height: wpx * h / w },
                                altText: { title: caption.slice(0, 60), description: caption, name: path.basename(rel) } })],
    }),
    new Paragraph({ spacing: { after: 200 }, children: runs(caption, { size: 18, color: "444444", italics: true }) }),
  ];
}

// ---------- tables ----------
function table(lines) {
  const rows = lines.filter((l, i) => i !== 1)    // drop the |---| line
    .map(l => l.trim().replace(/^\||\|$/g, "").split("|").map(c => c.trim()));
  const ncol = rows[0].length;
  // column widths: proportional to the longest cell text, with a floor
  const len = Array.from({ length: ncol }, (_, j) => Math.max(...rows.map(r => (r[j] || "").length), 4));
  const total = len.reduce((a, b) => a + b, 0);
  const widths = len.map(x => Math.round(TEXT_WIDTH_DXA * x / total));
  widths[ncol - 1] += TEXT_WIDTH_DXA - widths.reduce((a, b) => a + b, 0);
  const border = { style: BorderStyle.SINGLE, size: 4, color: "BBBBBB" };
  const borders = { top: border, bottom: border, left: border, right: border };
  return new Table({
    width: { size: TEXT_WIDTH_DXA, type: WidthType.DXA }, columnWidths: widths,
    rows: rows.map((r, i) => new TableRow({
      tableHeader: i === 0,
      children: r.map((c, j) => new TableCell({
        width: { size: widths[j], type: WidthType.DXA }, borders,
        margins: { top: 40, bottom: 40, left: 80, right: 80 },
        shading: i === 0 ? { type: ShadingType.CLEAR, fill: "EEF2F7", color: "auto" } : undefined,
        children: [new Paragraph({ children: runs(c, { size: 18, bold: i === 0 || undefined }) })],
      })),
    })),
  });
}

// ---------- block parser ----------
function build(md) {
  md = md.replace(/<!-- docx:skip -->[\s\S]*?<!-- \/docx:skip -->/g, "");
  const lines = md.split("\n");
  const body = [];
  let para = [];
  let instance = 0, lastWasNumber = false;
  const flush = () => {
    if (para.length) body.push(new Paragraph({ spacing: { after: 140 }, children: runs(para.join(" ")) }));
    para = [];
  };
  for (let i = 0; i < lines.length; i++) {
    const line = lines[i];
    let m;
    if (!line.trim()) { flush(); continue; }
    if (!line.match(/^\s*\d+\. /) && !line.match(/^\s+(- )/)) lastWasNumber = false;
    if ((m = line.match(/^(#{1,3}) (.*)$/))) {
      flush();
      const level = [HeadingLevel.TITLE, HeadingLevel.HEADING_1, HeadingLevel.HEADING_2][m[1].length - 1];
      body.push(new Paragraph({ heading: level, children: runs(m[2]) }));
      continue;
    }
    if ((m = line.match(/^!\[(.*)\]\((.*)\)\s*$/))) { flush(); body.push(...figure(m[1], m[2])); continue; }
    if (line.trim().startsWith("|")) {
      flush();
      const block = [];
      while (i < lines.length && lines[i].trim().startsWith("|")) block.push(lines[i++]);
      i--;
      body.push(table(block), new Paragraph({ spacing: { after: 120 }, children: [] }));
      continue;
    }
    if ((m = line.match(/^(\s*)(- |\d+\. )(.*)$/))) {
      flush();
      let text = m[3];
      while (i + 1 < lines.length && lines[i + 1].match(/^\s+\S/) && !lines[i + 1].match(/^\s*(- |\d+\. )/)) {
        text += " " + lines[++i].trim();
      }
      const level = Math.min(Math.floor(m[1].length / 2), 2);
      const numbered = /\d/.test(m[2]);
      if (numbered && !lastWasNumber && level === 0) instance++;
      if (numbered) lastWasNumber = true;
      body.push(new Paragraph({
        numbering: numbered ? { reference: "numbers", level, instance } : { reference: "bullets", level },
        spacing: { after: 80 }, children: runs(text),
      }));
      continue;
    }
    para.push(line.trim());
  }
  flush();
  return body;
}

const bulletLevels = [0, 1, 2].map(l => ({
  level: l, format: LevelFormat.BULLET, text: ["•", "◦", "▪"][l], alignment: AlignmentType.LEFT,
  style: { paragraph: { indent: { left: 360 * (l + 1), hanging: 260 } } },
}));
const numberLevels = [0, 1, 2].map(l => ({
  level: l, format: [LevelFormat.DECIMAL, LevelFormat.LOWER_LETTER, LevelFormat.LOWER_ROMAN][l],
  text: `%${l + 1}.`, alignment: AlignmentType.LEFT,
  style: { paragraph: { indent: { left: 360 * (l + 1), hanging: 300 } } },
}));

const doc = new Document({
  creator: "Nikolas Posavec",
  title: "Refractive-index sweep on the Γ 7°, ρ 100% particle",
  styles: {
    default: { document: { run: { font: FONT, size: 22 } } },
    paragraphStyles: [
      { id: "Title", name: "Title", basedOn: "Normal", next: "Normal",
        run: { font: FONT, size: 36, bold: true, color: "1F2A44" },
        paragraph: { spacing: { before: 0, after: 200 }, keepNext: true } },
      { id: "Heading1", name: "Heading 1", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { font: FONT, size: 28, bold: true, color: "1F2A44" },
        paragraph: { spacing: { before: 280, after: 120 }, keepNext: true, outlineLevel: 0 } },
      { id: "Heading2", name: "Heading 2", basedOn: "Normal", next: "Normal", quickFormat: true,
        run: { font: FONT, size: 24, bold: true, color: "1F2A44" },
        paragraph: { spacing: { before: 200, after: 100 }, keepNext: true, outlineLevel: 1 } },
    ],
  },
  numbering: { config: [{ reference: "bullets", levels: bulletLevels },
                        { reference: "numbers", levels: numberLevels }] },
  sections: [{
    properties: { page: { size: { width: 12240, height: 15840 },
                          margin: { top: 1440, bottom: 1440, left: 1440, right: 1440 } } },
    children: build(fs.readFileSync(SRC, "utf8")),
  }],
});

Packer.toBuffer(doc).then(buf => {
  fs.writeFileSync(OUT, buf);
  console.log(`wrote ${path.relative(path.join(HERE, "..", ".."), OUT)}`);
});
