// Run with the folder containing the local Node installation as the argument.
const path = require("node:path");
const fs = require("node:fs");
const modules = path.resolve(process.argv[2], "node_modules");
const output = path.resolve(process.argv[2], "dist");
require(path.join(modules, "esbuild")).buildSync({
  entryPoints: [path.join(__dirname, "editor.jsx")],
  nodePaths: [modules],
  bundle: true, minify: true, outdir: output,
  define: {"process.env.NODE_ENV": '"production"'},
  loader: {".woff2":"file", ".woff":"file", ".svg":"dataurl", ".ttf":"file"}
});
fs.copyFileSync(path.join(__dirname, "index.html"), path.join(output, "index.html"));
