// Run with the folder containing the local Node installation as the argument.
const path = require("node:path");
const fs = require("node:fs");
const modules = path.resolve(process.argv[2], "node_modules");
const output = process.argv[3] ? path.resolve(process.argv[3]) : path.resolve(process.argv[2], "dist");
const build = require(path.join(modules, "esbuild")).buildSync({
  metafile: true,
  entryPoints: [path.join(__dirname, "editor.jsx")],
  nodePaths: [modules],
  bundle: true, minify: true, outdir: output,
  define: {"process.env.NODE_ENV": '"production"'},
  loader: {".woff2":"file", ".woff":"file", ".svg":"dataurl", ".ttf":"file"}
});
fs.copyFileSync(path.join(__dirname, "index.html"), path.join(output, "index.html"));

// Collect notices from the packages actually included by esbuild.
const packages = new Map();
for (const input of Object.keys(build.metafile.inputs)) {
  if (input.startsWith("(") || !input.includes("node_modules")) continue;
  let dir = path.dirname(path.resolve(input));
  while (dir !== path.dirname(dir)) {
    const manifest = path.join(dir, "package.json");
    if (fs.existsSync(manifest)) {
      const info = JSON.parse(fs.readFileSync(manifest, "utf8"));
      if (info.name) {
        packages.set(`${info.name}@${info.version}`, dir);
        break;
      }
    }
    dir = path.dirname(dir);
  }
}
const notices = ["Bundled and minified for Organic Chemistry Toolkit.",
  "Ketcher and Indigo: EPAM Life Sciences, Apache-2.0. https://github.com/epam/ketcher"];
for (const [name, dir] of [...packages].sort()) {
  notices.push(`\n--- ${name} ---`);
  const files = fs.readdirSync(dir).filter(f => /^(licen[sc]e|notice)(\..*)?$/i.test(f));
  if (!files.length && name.startsWith("ketcher-")) {
    notices.push("Apache License 2.0 (full text below)");
  } else if (!files.length) {
    throw new Error(`Missing license for ${name}`);
  }
  for (const file of files) notices.push(fs.readFileSync(path.join(dir, file), "utf8"));
}
if (!notices.some(n => n.includes("Apache License") && n.includes("Version 2.0, January 2004")))
  throw new Error("Missing Apache License 2.0");
fs.writeFileSync(path.join(output, "THIRD-PARTY-NOTICES.txt"), notices.join("\n"));
