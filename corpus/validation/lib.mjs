import fs from "node:fs";
import path from "node:path";
import crypto from "node:crypto";
import { fileURLToPath } from "node:url";

export const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "../..");
export const CORPUS = path.join(ROOT, "corpus");
export const TRACKS = new Set(["public", "simulated", "real"]);
export const STUDY_STATUSES = new Set(["planned", "active", "done"]);
export const CONFIDENCE = new Set(["high", "medium", "low"]);
export const CLAIM_STATUSES = new Set(["supported", "contested", "unsupported"]);
export const RESTRICTED = /\bCC[- ]?BY[- ]?NC\b|non[- ]commercial|\bGPL\b|\brestricted\b|metadata-only/i;
export const REQUIRED_EXCLUSIONS = ["MEMORIA.md", "memory/", "colaboracao/", "ARQUIVO_COMPLETO.md", "_PRIVADO_DCJ_NAO_COMPARTILHAR/"];

export const abs = (rel) => path.join(ROOT, rel);
export const exists = (rel) => fs.existsSync(abs(rel));
export const readText = (rel) => fs.readFileSync(abs(rel), "utf8");
export const sha256 = (buf) => "sha256:" + crypto.createHash("sha256").update(buf).digest("hex");
export const lineCount = (text) => text.split(/\r?\n/).length;

export function listFiles(dir, acc = []) {
  for (const ent of fs.readdirSync(dir, { withFileTypes: true })) {
    if (ent.name === "node_modules" || ent.name === ".git") continue;
    const p = path.join(dir, ent.name);
    if (ent.isDirectory()) listFiles(p, acc);
    else acc.push(p);
  }
  return acc;
}

export function unquote(value) {
  const s = String(value).trim();
  if ((s.startsWith('"') && s.endsWith('"')) || (s.startsWith("'") && s.endsWith("'"))) return s.slice(1, -1);
  return s;
}

export function backtickTokens(text) {
  return [...text.matchAll(/`([^`]+)`/g)].map((m) => m[1].trim());
}

export function stripTicks(s) {
  return String(s).replace(/^`|`$/g, "").trim();
}

export function readJsonl(rel) {
  return readText(rel).split(/\r?\n/).filter((l) => l.trim()).map((line, i) => {
    try { return JSON.parse(line); }
    catch (e) { throw new Error(`${rel}:${i + 1}: invalid JSON (${e.message})`); }
  });
}
