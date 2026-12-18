# d3 bundle for the ModelGraph widget

The ModelGraph widget (`psctb/utils/model_graph/`) draws with [d3](https://d3js.org).
A minified copy of the parts of d3 it uses is committed as
`psctb/utils/model_graph/js/d3.bundle.js`, with d3's licence in `LICENSE-d3.txt`, so that
installing, building or using psctb never needs node or internet access.

This folder is the recipe for that file. It only has to be run again to update d3 or to
use more of it (add the export to `d3-entry.js`). The widget's own code
(`psctb/utils/model_graph/js/widget.js`) is plain JavaScript and needs no build.

Requirements: node and npm. From this folder:

```
npm install    # d3 and esbuild at the exact versions in package-lock.json
npm run build  # writes d3.bundle.js and LICENSE-d3.txt
```

To move to a newer d3: `npm install --save-dev --save-exact d3@latest esbuild@latest`,
then `npm run build`, and commit `package.json`, `package-lock.json` and the two
generated files. `node_modules/` is not committed.
