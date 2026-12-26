import React from "react";
import {createRoot} from "react-dom/client";
import {Editor} from "ketcher-react";
import {StandaloneStructServiceProvider} from "ketcher-standalone";
import "ketcher-react/dist/index.css";
import {enableTouch} from "./touch";

const byId = id => document.getElementById(id);
const field = byId("structure");
const status = message => { byId("status").textContent = message; };
const origin = document.referrer && new URL(document.referrer).origin;
const send = data => {
  if (origin && window.parent !== window) window.parent.postMessage(data, origin);
};

async function init(editor) {
  async function load() {
    try {
      await editor.setMolecule(field.value.trim());
      status("Edit the molecule, then choose Use drawing.");
    } catch (error) { status(String(error)); }
  }
  byId("load").onclick = load;
  byId("use").onclick = async () => {
    try {
      const smiles = await editor.getSmiles();
      if (!smiles) return status("Draw a molecule first.");
      const molfile = await editor.getMolfile();
      field.value = smiles;
      send({type:"octk-target", smiles, molfile});
      status("SMILES updated.");
    } catch (error) { status(String(error)); }
  };
  window.addEventListener("message", event => {
    if (event.source !== parent || event.origin !== origin || event.data?.type !== "octk-load") return;
    field.value = event.data.smiles;
    load();
  });
  byId("load").disabled = byId("use").disabled = false;
  if (window.parent === window) await load();
  else send({type:"octk-ready"});
}

// Ketcher can initialize more than once. Register gesture handlers once per frame.
enableTouch(byId("editor"));
createRoot(byId("editor")).render(
  <Editor staticResourcesUrl="./" disableMacromoleculesEditor
    structServiceProvider={new StandaloneStructServiceProvider()}
    onInit={init} errorHandler={error => status(String(error))} />
);
