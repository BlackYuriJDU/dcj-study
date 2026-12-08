#!/usr/bin/env node
/**
 * make_release.mjs — regenera o manifesto de release com os hashes correntes.
 *
 * O manifesto é a face pública do corpus: ele trava sha256 de cada arquivo.
 * Editar INDEX.md ou numbers.json invalida as entradas antigas, então o
 * manifesto precisa ser regerado ANTES de rodar `validate.mjs --release`.
 *
 * Uso:
 *   node corpus/validation/make_release.mjs            # reescreve o manifesto
 *   node corpus/validation/make_release.mjs --check     # só compara, não escreve
 *   node corpus/validation/make_release.mjs --notes "texto"
 *
 * Campos de aprovação (`approved_by`, `approved_at`) são preservados só se nenhum
 * arquivo mudou; se mudou, voltam a null (a aprovação era do conteúdo anterior).
 * Aprovar release não é trabalho de script.
 */

import fs from "node:fs";
import path from "node:path";
import crypto from "node:crypto";
import { fileURLToPath } from "node:url";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const ROOT = path.resolve(HERE, "..", "..");
const CORPUS = path.join(ROOT, "corpus");
const MANIFEST = path.join(CORPUS, "releases", "corpus-v0.1.json");

// Fora do escopo de publicacao: codigo do validador, saida gerada dele e o
// proprio manifesto (que nao pode conter o proprio hash).
const SKIP = [
  /^corpus\/validation\/[^/]+\.mjs$/,
  /^corpus\/validation\/[^/]+\.json$/,
  /^corpus\/releases\/[^/]+\.json$/,
];

const FORBIDDEN = /(^|\/)(?:_PRIVADO_|dcj-private)|(^|\/)[^/]*\.bundle$|(^|\/)\.env(\..*)?$|(^|\/)pasted[^/]*$/;

function walk(dir, out = []) {
  for (const entry of fs.readdirSync(dir, { withFileTypes: true })) {
    const full = path.join(dir, entry.name);
    if (entry.isDirectory()) walk(full, out);
    else if (entry.isFile()) out.push(full);
  }
  return out;
}

function sha256(file) {
  return "sha256:" + crypto.createHash("sha256").update(fs.readFileSync(file)).digest("hex");
}

const arg = (name, fallback = null) => {
  const i = process.argv.indexOf(name);
  return i >= 0 && process.argv[i + 1] ? process.argv[i + 1] : fallback;
};
const checkOnly = process.argv.includes("--check");

const manifest = JSON.parse(fs.readFileSync(MANIFEST, "utf8"));

const files = walk(CORPUS)
  .map((full) => path.relative(ROOT, full).replace(/\\/g, "/"))
  .filter((rel) => !SKIP.some((re) => re.test(rel)))
  .filter((rel) => !FORBIDDEN.test(rel))
  .sort()
  .map((rel) => ({ path: rel, sha256: sha256(path.join(ROOT, rel)) }));

const before = new Map((manifest.files || []).map((f) => [f.path, f.sha256]));
const after = new Map(files.map((f) => [f.path, f.sha256]));

const added = files.filter((f) => !before.has(f.path)).map((f) => f.path);
const removed = (manifest.files || []).filter((f) => !after.has(f.path)).map((f) => f.path);
const changed = files.filter((f) => before.has(f.path) && before.get(f.path) !== f.sha256).map((f) => f.path);

console.log(`arquivos no manifesto: ${(manifest.files || []).length} -> ${files.length}`);
for (const p of added) console.log(`  + ${p}`);
for (const p of removed) console.log(`  - ${p}`);
for (const p of changed) console.log(`  ~ ${p}`);
if (!added.length && !removed.length && !changed.length) console.log("  (nada mudou)");

if (checkOnly) {
  const drift = added.length + removed.length + changed.length;
  console.log(drift ? `DRIFT: ${drift}` : "OK: manifesto em dia");
  process.exit(drift ? 1 : 0);
}

const notes = arg("--notes", null) || manifest.notes;
// Uma aprovação vale para o conteúdo aprovado. Se qualquer arquivo mudou, ela
// não se estende ao conteúdo novo: approved_by/approved_at voltam a null.
const mudou = added.length + removed.length + changed.length > 0;
const aprovacao = mudou
  ? { approved_by: null, approved_at: null }
  : { approved_by: manifest.approved_by ?? null, approved_at: manifest.approved_at ?? null };
if (mudou && manifest.approved_by) {
  console.log(`aprovação de ${manifest.approved_by} removida: o conteúdo mudou e precisa de nova aprovação`);
}
const next = {
  ...manifest,
  ...aprovacao,
  regenerated_at: new Date().toISOString().slice(0, 10),
  files,
  notes,
};
fs.writeFileSync(MANIFEST, JSON.stringify(next, null, 2) + "\n", "utf8");
console.log(`escrito: ${path.relative(ROOT, MANIFEST)}`);
