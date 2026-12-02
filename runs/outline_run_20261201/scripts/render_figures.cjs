const fs = require("node:fs");
const path = require("node:path");
const { chromium } = require("playwright");

const root = path.resolve(__dirname, "..");
const sourceDir = path.join(root, "figures", "svg");
const pngDir = path.join(root, "figures", "png");
const pdfDir = path.join(root, "figures", "pdf");
fs.mkdirSync(pngDir, { recursive: true });
fs.mkdirSync(pdfDir, { recursive: true });

async function main() {
  const browser = await chromium.launch({
    executablePath: "C:\\Program Files\\Google\\Chrome\\Application\\chrome.exe",
    headless: true,
  });

  try {
    for (const file of fs.readdirSync(sourceDir).filter((name) => name.endsWith(".svg")).sort()) {
      const svgPath = path.join(sourceDir, file);
      const svg = fs.readFileSync(svgPath, "utf8");
      const viewBox = svg.match(/viewBox="0 0 (\d+) (\d+)"/);
      if (!viewBox) throw new Error(`Missing viewBox in ${file}`);
      const height = Number(viewBox[2]);
      const page = await browser.newPage({
        viewport: { width: 1200, height },
        deviceScaleFactor: 1.725,
      });
      await page.setContent(
        `<!doctype html><style>html,body{margin:0;padding:0;width:1200px;height:${height}px;overflow:hidden;background:#fff}svg{display:block;width:1200px;height:${height}px}</style>${svg}`,
        { waitUntil: "load" },
      );
      const base = path.basename(file, ".svg");
      await page.screenshot({
        path: path.join(pngDir, `${base}.png`),
        clip: { x: 0, y: 0, width: 1200, height },
      });
      await page.pdf({
        path: path.join(pdfDir, `${base}.pdf`),
        width: "6.9in",
        height: `${(height / 1200) * 6.9}in`,
        printBackground: true,
        margin: { top: "0", right: "0", bottom: "0", left: "0" },
      });
      await page.close();
      console.log(`Rendered ${base}`);
    }
  } finally {
    await browser.close();
  }
}

main().catch((error) => {
  console.error(error);
  process.exitCode = 1;
});
