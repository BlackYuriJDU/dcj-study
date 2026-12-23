#!/usr/bin/env node
/**
 * run.mjs — executa os alvos de aceitacao declarados em registry.json.
 *
 * Contrato: se um check falha, o numero que ele cobre nao esta aceito, mesmo
 * que exista no relatorio. Nao ha modo "ignore".
 *
 * Uso:
 *   node pipeline/acceptance/run.mjs              # todos
 *   node pipeline/acceptance/run.mjs nfl-mde-repro
 *   node pipeline/acceptance/run.mjs --list
 *
 * Saida: uma linha por check, exit 1 se qualquer um falhar.
 */

import fs from "node:fs";
import path from "node:path";
import crypto from "node:crypto";
import { execFileSync } from "node:child_process";
import { fileURLToPath } from "node:url";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const ROOT = path.resolve(HERE, "..", "..");
const REGISTRY = path.join(HERE, "registry.json");

const registry = JSON.parse(fs.readFileSync(REGISTRY, "utf8"));
const checks = registry.checks || [];
const only = process.argv.slice(2).filter((a) => !a.startsWith("--"));

if (process.argv.includes("--list")) {
  for (const c of checks) console.log(`${c.id}\t${c.analysis}\t${c.command.join(" ")}`);
  process.exit(0);
}

const picked = only.length ? checks.filter((c) => only.includes(c.id)) : checks;
for (const id of only) {
  if (!checks.some((c) => c.id === id)) {
    console.error(`check desconhecido: ${id}`);
    process.exit(2);
  }
}

function sha256(file) {
  return "sha256:" + crypto.createHash("sha256").update(fs.readFileSync(file)).digest("hex");
}

const results = [];
let failed = 0;

for (const c of picked) {
  const started = Date.now();
  let status = "ok";
  let detail = "";
  try {
    const venv = path.join(ROOT, ".venv", "bin", "python");
    const prog = c.command[0] === "python" && fs.existsSync(venv) ? venv : c.command[0];
    const out = execFileSync(prog, c.command.slice(1), {
      cwd: ROOT,
      encoding: "utf8",
      stdio: ["ignore", "pipe", "pipe"],
    });
    if (c.kind === "exit0+hash") {
      const target = path.join(ROOT, c.artifact);
      const got = sha256(target);
      if (got !== c.sha256) {
        status = "FALHA";
        detail = `hash ${got.slice(0, 19)}... != ${String(c.sha256).slice(0, 19)}...`;
      } else {
        detail = got.slice(0, 19) + "...";
      }
    } else {
      const tail = (out || "").trim().split(/\r?\n/).map((s) => s.trim()).filter(Boolean)
        .filter((s) => !/^[{}[\],]+$/.test(s));
      const pick = [...tail].reverse().find((s) => /^(ok|OK|dry-run|DRIFT|nada)\b/.test(s));
      detail = pick || "exit 0";
    }
  } catch (e) {
    status = "FALHA";
    const err = String(e.stderr || e.message || "").trim().split(/\r?\n/).filter(Boolean);
    detail = err.slice(-2).join(" | ") || `exit ${e.status}`;
  }
  if (status !== "ok") failed += 1;
  results.push({ id: c.id, analysis: c.analysis, status, ms: Date.now() - started, detail });
}

const width = Math.max(...results.map((r) => r.id.length));
for (const r of results) {
  console.log(`${r.status === "ok" ? "ok   " : "FALHA"}  ${r.id.padEnd(width)}  ${String(r.ms).padStart(6)}ms  ${r.detail}`);
}

console.log("");
console.log(`${results.length - failed}/${results.length} aceitos`);
if (failed) {
  console.log("numero nao aceito: corrija ou remova o check com justificativa no CHANGELOG.md");
  process.exit(1);
}
