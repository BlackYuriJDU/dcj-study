import fs from "node:fs";
import path from "node:path";
import {
  numericTokens,
  ROOT, CORPUS, TRACKS, STUDY_STATUSES, CONFIDENCE, CLAIM_STATUSES, RESTRICTED,
  REQUIRED_EXCLUSIONS, abs, exists, readText, sha256, lineCount, listFiles,
  backtickTokens, stripTicks, readJsonl
} from "./lib.mjs";
import { parseFrontmatter, parseIndex, parseJsonBlocks, parseTableSection } from "./parsers.mjs";

const releaseMode = process.argv.includes("--release");
const result = {
  ok: true,
  generated_at: new Date().toISOString(),
  // Rotulo publico fixo: o basename local carrega o nome do caso e nao pode
  // entrar no snapshot versionado (ver tests/test_consistencia_docs.py).
  root: "dcj-study",
  release_mode: releaseMode,
  checks: []
};

function run(name, fn, skipped = false, reason = "") {
  if (skipped) {
    result.checks.push({ name, ok: true, skipped: true, reason, errors: [], warnings: [] });
    return;
  }
  const errors = [];
  const warnings = [];
  try { fn(errors, warnings); }
  catch (e) { errors.push(e.message); }
  const ok = errors.length === 0;
  if (!ok) result.ok = false;
  result.checks.push({ name, ok, errors, warnings });
}

// ---- load corpus ----
const indexText = exists("corpus/studies/INDEX.md") ? readText("corpus/studies/INDEX.md") : "";
const indexRows = parseIndex(indexText);
const indexById = new Map(indexRows.map((r) => [r.id, r]));

const studiesDir = path.join(CORPUS, "studies");
const cardFiles = fs.existsSync(studiesDir)
  ? fs.readdirSync(studiesDir).filter((f) => f.endsWith(".md") && f !== "INDEX.md")
  : [];
const cards = new Map();
for (const f of cardFiles) {
  const id = f.replace(/\.md$/, "");
  const text = readText(`corpus/studies/${f}`);
  cards.set(id, { file: f, text, fm: parseFrontmatter(text) });
}

const evidence = exists("corpus/evidence/evidence.jsonl") ? readJsonl("corpus/evidence/evidence.jsonl") : [];
const evidenceById = new Map(evidence.map((e) => [e.evidence_id, e]));

const SOURCE_WINDOW = 7;
const numbersDoc = exists("corpus/numbers.json") ? JSON.parse(readText("corpus/numbers.json")) : { schema_version: 0, numbers: [] };
const numbers = Array.isArray(numbersDoc.numbers) ? numbersDoc.numbers : [];
const numbersById = new Map(numbers.map((n) => [n.number_id, n]));

const claimsDir = path.join(CORPUS, "claims");
const claimFiles = fs.existsSync(claimsDir)
  ? fs.readdirSync(claimsDir).filter((f) => f.endsWith(".md") && f !== "README.md")
  : [];
const claims = [];
for (const f of claimFiles) {
  const text = readText(`corpus/claims/${f}`);
  for (const c of parseJsonBlocks(text)) claims.push({ ...c, __file: f });
}
const claimsById = new Map(claims.map((c) => [c.claim_id, c]));

const findingsDir = path.join(CORPUS, "findings");
const findingFiles = fs.existsSync(findingsDir)
  ? fs.readdirSync(findingsDir).filter((f) => f.endsWith(".md") && f !== "README.md")
  : [];
const findings = new Map();
for (const f of findingFiles) {
  const id = f.replace(/\.md$/, "");
  findings.set(id, { file: f, text: readText(`corpus/findings/${f}`) });
}

const runs = exists(".openscience/runs.jsonl") ? readJsonl(".openscience/runs.jsonl") : [];
const runById = new Map(runs.map((r) => [r.runId, r]));

const FORBIDDEN = /(^|\/)(?:_PRIVADO_|dcj-private)|(^|\/)[^/]*\.bundle$|(^|\/)\.env(\..*)?$|(^|\/)pasted[^/]*$/;
const ID_RE = /^[A-Za-z0-9-]+:[A-Za-z0-9:_-]+$/;

// ---- checks ----

run("schema", (errors, warnings) => {
  if (!indexRows.length) errors.push("INDEX has no study rows");
  if (new Set(indexRows.map((r) => r.id)).size !== indexRows.length) errors.push("duplicate study id in INDEX");
  if (!cards.size) errors.push("no study cards found");

  const cardRequired = ["id", "title", "track", "status", "question", "data", "methods", "evidence", "license", "owner", "next"];
  for (const [id, c] of cards) {
    if (!c.fm) { errors.push(`${id}: missing frontmatter`); continue; }
    for (const k of cardRequired) if (!(k in c.fm)) errors.push(`${id}: frontmatter missing ${k}`);
    for (const k of ["data", "methods", "evidence"]) {
      if (!Array.isArray(c.fm[k])) errors.push(`${id}: frontmatter ${k} must be an array`);
    }
    if ("cites" in c.fm) {
      if (!Array.isArray(c.fm.cites)) errors.push(`${id}: frontmatter cites must be an array`);
      else for (const s of c.fm.cites) if (!indexById.has(s)) errors.push(`${id}: cites unknown study ${s}`);
    }
    if (!TRACKS.has(c.fm.track)) errors.push(`${id}: invalid track ${c.fm.track}`);
    if (!STUDY_STATUSES.has(c.fm.status)) errors.push(`${id}: invalid status ${c.fm.status}`);
  }

  if (!evidence.length) errors.push("evidence.jsonl is empty");
  for (const e of evidence) {
    for (const k of ["evidence_id", "study_id", "track", "source", "source_path", "value", "unit", "hash", "license", "retrieved"]) {
      if (!(k in e) || e[k] === "" || e[k] === null) errors.push(`${e.evidence_id || "?"}: missing ${k}`);
    }
    if (!Number.isInteger(e.source_line)) errors.push(`${e.evidence_id}: source_line must be an integer`);
    if (e.hash && !/^sha256:[0-9a-f]{64}$/.test(e.hash)) errors.push(`${e.evidence_id}: bad hash format`);
    if (e.payload !== false) errors.push(`${e.evidence_id}: payload must be false`);
  }

  if (numbersDoc.schema_version !== 1) errors.push("numbers.json schema_version must be 1");
  if (!Array.isArray(numbersDoc.numbers)) errors.push("numbers.json numbers must be an array");
  for (const n of numbers) {
    for (const k of ["number_id", "study_id", "value", "unit", "evidence_id", "context"]) {
      if (!(k in n) || n[k] === "" || n[k] === null) errors.push(`${n.number_id || "?"}: missing ${k}`);
    }
  }

  for (const c of claims) {
    for (const k of ["claim_id", "study_id", "track", "claim", "confidence", "status", "limits"]) {
      if (!(k in c) || c[k] === "" || c[k] === null) errors.push(`${c.claim_id || "?"}: missing ${k}`);
    }
    for (const k of ["evidence_ids", "number_ids"]) {
      if (!Array.isArray(c[k])) errors.push(`${c.claim_id || "?"}: ${k} must be an array`);
    }
    if (!CONFIDENCE.has(c.confidence)) errors.push(`${c.claim_id}: invalid confidence`);
    if (!CLAIM_STATUSES.has(c.status)) errors.push(`${c.claim_id}: invalid status`);
  }

  for (const [id, f] of findings) {
    const rows = parseTableSection(f.text, "Números citados");
    if (!rows || rows.length === 0) errors.push(`${id}: missing non-empty "Números citados" table`);
  }
});

run("study", (errors) => {
  for (const r of indexRows) {
    if (r.link !== `${r.id}.md`) errors.push(`INDEX: ${r.id} link must be ${r.id}.md`);
  }
  for (const r of indexRows) if (!cards.has(r.id)) errors.push(`INDEX: card missing for ${r.id}`);
  for (const id of cards.keys()) if (!indexById.has(id)) errors.push(`card without INDEX row: ${id}`);

  for (const [id, c] of cards) {
    if (!c.fm) continue;
    if (c.fm.id !== id) errors.push(`${id}: frontmatter id is ${c.fm.id}`);
    const row = indexById.get(id);
    if (!row) continue;
    if (c.fm.track !== row.track) errors.push(`${id}: track differs from INDEX`);
    if (c.fm.status !== row.status) errors.push(`${id}: status differs from INDEX`);
  }

  for (const e of evidence) if (!indexById.has(e.study_id)) errors.push(`evidence ${e.evidence_id}: unknown study ${e.study_id}`);
  for (const n of numbers) if (!indexById.has(n.study_id)) errors.push(`number ${n.number_id}: unknown study ${n.study_id}`);
  for (const c of claims) if (!indexById.has(c.study_id)) errors.push(`claim ${c.claim_id}: unknown study ${c.study_id}`);
  for (const id of findings.keys()) if (!indexById.has(id)) errors.push(`finding ${id}: unknown study`);
});

run("track", (errors) => {
  for (const e of evidence) {
    if (!TRACKS.has(e.track)) errors.push(`${e.evidence_id}: invalid track ${e.track}`);
    const card = cards.get(e.study_id);
    if (card?.fm && e.track !== card.fm.track) errors.push(`${e.evidence_id}: track ${e.track} != card ${card.fm.track}`);
  }
  for (const c of claims) {
    if (!TRACKS.has(c.track)) errors.push(`${c.claim_id}: invalid track ${c.track}`);
    const card = cards.get(c.study_id);
    if (card?.fm && c.track !== card.fm.track) errors.push(`${c.claim_id}: track ${c.track} != card ${card.fm.track}`);
  }
  for (const [id, c] of cards) {
    if (c.fm && !TRACKS.has(c.fm.track)) errors.push(`${id}: invalid card track`);
  }
});

run("evidence", (errors) => {
  const seen = new Set();
  for (const e of evidence) {
    if (seen.has(e.evidence_id)) errors.push(`duplicate evidence_id: ${e.evidence_id}`);
    seen.add(e.evidence_id);
    if (!indexById.has(e.study_id)) errors.push(`${e.evidence_id}: unknown study`);
    if (!e.source_path || path.isAbsolute(e.source_path) || e.source_path.split("/").includes("..")) {
      errors.push(`${e.evidence_id}: source_path must be relative and inside the project`);
      continue;
    }
    if (!exists(e.source_path)) { errors.push(`${e.evidence_id}: source_path not found: ${e.source_path}`); continue; }
    const buf = fs.readFileSync(abs(e.source_path));
    const text = buf.toString("utf8");
    if (!Number.isInteger(e.source_line) || e.source_line < 1 || e.source_line > lineCount(text)) {
      errors.push(`${e.evidence_id}: source_line out of range: ${e.source_line}`);
    }
    if (e.hash !== sha256(buf)) errors.push(`${e.evidence_id}: hash mismatch for ${e.source_path}`);
    if (e.script && !exists(e.script)) errors.push(`${e.evidence_id}: script not found: ${e.script}`);
    if (e.run_id) {
      const run = runById.get(e.run_id);
      if (!run) errors.push(`${e.evidence_id}: run_id not found: ${e.run_id}`);
      else if (e.script) {
        const codePaths = (run.code || []).map((c) => c.path);
        const cmd = String(run.command || "");
        if (!codePaths.includes(e.script) && !cmd.includes(path.basename(e.script))) {
          errors.push(`${e.evidence_id}: run ${e.run_id} does not reference ${e.script}`);
        }
      }
    }
  }
});

run("numbers", (errors) => {
  const seen = new Set();
  for (const n of numbers) {
    if (seen.has(n.number_id)) errors.push(`duplicate number_id: ${n.number_id}`);
    seen.add(n.number_id);
    const e = evidenceById.get(n.evidence_id);
    if (!e) errors.push(`${n.number_id}: evidence_id not found: ${n.evidence_id}`);
    else if (e.study_id !== n.study_id) errors.push(`${n.number_id}: study_id differs from evidence`);
    if (!e) continue;
    // O valor tem de estar na evidência e na fonte: o primeiro número na linha citada, os demais entre a linha de cima e
    // SOURCE_WINDOW linhas abaixo.
    // `derived` (texto) na evidência declara o valor que nenhuma linha traz escrito.
    const want = numericTokens(n.value);
    const inEvidence = new Set(numericTokens(e.value));
    if (want.some((v) => !inEvidence.has(v))) errors.push(`${n.number_id}: value ${n.value} not in evidence value: ${e.value}`);
    if (e.derived || !want.length || !e.source_path || !exists(e.source_path) || !Number.isInteger(e.source_line)) continue;
    const lines = readText(e.source_path).split(/\r?\n/);
    const at = new Set(numericTokens(lines[e.source_line - 1] || ""));
    const near = new Set(numericTokens(lines.slice(Math.max(0, e.source_line - 2), e.source_line + SOURCE_WINDOW).join("\n")));
    if (!at.has(want[0]) || want.some((v) => !near.has(v))) {
      errors.push(`${n.number_id}: value ${n.value} not at ${e.source_path}:${e.source_line}`);
    }
  }
});

run("claims", (errors) => {
  const seen = new Set();
  for (const c of claims) {
    if (seen.has(c.claim_id)) errors.push(`duplicate claim_id: ${c.claim_id}`);
    seen.add(c.claim_id);
    const fileStudy = String(c.__file || "").replace(/\.md$/, "");
    if (c.study_id !== fileStudy) errors.push(`${c.claim_id}: study_id ${c.study_id} != file ${fileStudy}`);
    if (!String(c.claim_id || "").startsWith(`${c.study_id}:claim:`)) errors.push(`${c.claim_id}: claim_id prefix mismatch`);
    const card = cards.get(c.study_id);
    if (card?.fm && c.track !== card.fm.track) errors.push(`${c.claim_id}: track != card`);
    if (!Array.isArray(c.evidence_ids) || c.evidence_ids.length === 0) errors.push(`${c.claim_id}: evidence_ids empty`);
    for (const id of c.evidence_ids || []) {
      const e = evidenceById.get(id);
      if (!e) errors.push(`${c.claim_id}: evidence not found: ${id}`);
      else if (e.study_id !== c.study_id) errors.push(`${c.claim_id}: evidence from another study: ${id}`);
    }
    for (const id of c.number_ids || []) {
      const n = numbersById.get(id);
      if (!n) errors.push(`${c.claim_id}: number not found: ${id}`);
      else if (n.study_id !== c.study_id) errors.push(`${c.claim_id}: number from another study: ${id}`);
    }
    if (!CONFIDENCE.has(c.confidence)) errors.push(`${c.claim_id}: invalid confidence`);
    if (!CLAIM_STATUSES.has(c.status)) errors.push(`${c.claim_id}: invalid status`);
    if (!c.limits || !String(c.limits).trim()) errors.push(`${c.claim_id}: limits empty`);
  }
});

run("findings", (errors) => {
  for (const [id, f] of findings) {
    const rows = parseTableSection(f.text, "Números citados");
    if (!rows || rows.length === 0) { errors.push(`${id}: missing numbers table`); continue; }
    const own = cards.get(id)?.fm;
    const declared = Array.isArray(own?.cites) ? own.cites : [];
    const allowed = new Set([id, ...declared]);
    for (const row of rows) {
      if (row.length < 3) { errors.push(`${id}: malformed table row: ${row.join(" | ")}`); continue; }
      const nid = stripTicks(row[0]);
      const val = stripTicks(row[1]);
      const eid = stripTicks(row[2]);
      const n = numbersById.get(nid);
      if (!n) { errors.push(`${id}: number not found: ${nid}`); continue; }
      if (n.value !== val) errors.push(`${id}: ${nid} value ${val} != numbers.json ${n.value}`);
      if (n.evidence_id !== eid) errors.push(`${id}: ${nid} evidence ${eid} != numbers.json ${n.evidence_id}`);
      if (!allowed.has(n.study_id)) { errors.push(`${id}: ${nid} belongs to ${n.study_id} (declare it in cites)`); continue; }
      const src = cards.get(n.study_id)?.fm;
      if (src && own && src.track !== own.track) errors.push(`${id}: ${nid} crosses track ${src.track} -> ${own.track}`);
    }
    for (const token of backtickTokens(f.text)) {
      if (token.includes("/") || token.includes("\\")) continue;
      if (/^[a-z0-9-]+:claim:\d+$/.test(token)) {
        if (!claimsById.has(token)) errors.push(`${id}: claim not found: ${token}`);
        continue;
      }
      if (ID_RE.test(token)) {
        if (numbersById.has(token) || evidenceById.has(token)) continue;
        const study = token.split(":")[0];
        if (indexById.has(study)) errors.push(`${id}: unknown id: ${token}`);
      }
    }
  }
});

run("license", (errors) => {
  for (const e of evidence) {
    if (!e.license) errors.push(`${e.evidence_id}: license empty`);
    if (RESTRICTED.test(e.license || "")) {
      if (e.payload !== false) errors.push(`${e.evidence_id}: restricted license requires payload:false`);
      if ("data_path" in e || "raw" in e) errors.push(`${e.evidence_id}: restricted license must not carry a data path`);
      if (String(e.value).startsWith("data:")) errors.push(`${e.evidence_id}: restricted license must not carry inline data`);
    }
  }
  for (const [id, c] of cards) {
    const lic = String(c.fm?.license || "");
    if (!RESTRICTED.test(lic)) continue;
    if (!/metadata-only/i.test(lic)) errors.push(`${id}: restricted license must say metadata-only`);
    for (const d of c.fm?.data || []) {
      const s = String(d);
      if (/^(pipeline\/data|corpus)\//.test(s) || /\.(tsv|csv|xlsx|gz|bam|vcf|fastq)(\b|$)/i.test(s)) {
        errors.push(`${id}: restricted data entry looks like a local payload: ${s}`);
      }
    }
  }
});

const releaseDir = path.join(CORPUS, "releases");
const releaseFiles = fs.existsSync(releaseDir) ? fs.readdirSync(releaseDir).filter((f) => f.endsWith(".json")) : [];
if (!releaseFiles.length && !releaseMode) {
  run("public-face", () => {}, true, "no release manifest");
} else {
  run("public-face", (errors, warnings) => {
    if (!releaseFiles.length) { errors.push("--release requires a release manifest"); return; }
    for (const f of releaseFiles) {
      const rel = `corpus/releases/${f}`;
      let m;
      try { m = JSON.parse(readText(rel)); }
      catch (e) { errors.push(`${rel}: invalid JSON (${e.message})`); continue; }
      if (!m.release_id) errors.push(`${rel}: missing release_id`);
      if (!m.study_id || !indexById.has(m.study_id)) errors.push(`${rel}: invalid study_id`);
      if (!TRACKS.has(m.track)) errors.push(`${rel}: invalid track`);
      if (!Array.isArray(m.files) || m.files.length === 0) errors.push(`${rel}: files must be a non-empty array`);
      if (!Array.isArray(m.excluded) || !REQUIRED_EXCLUSIONS.every((x) => m.excluded.includes(x))) {
        errors.push(`${rel}: excluded must include ${REQUIRED_EXCLUSIONS.join(", ")}`);
      }
      if (!m.licenses || typeof m.licenses !== "object") errors.push(`${rel}: missing licenses map`);
      if (!m.approved_by) {
        if (releaseMode) errors.push(`${rel}: release not approved (approved_by is null)`);
        else warnings.push(`${rel}: draft (approved_by is null)`);
      }
      for (const entry of m.files || []) {
        const relPath = typeof entry === "string" ? entry : entry?.path;
        if (!relPath) { errors.push(`${rel}: file entry without path`); continue; }
        const norm = String(relPath).replace(/\\/g, "/");
        if (FORBIDDEN.test(norm)) errors.push(`${rel}: forbidden path in release: ${norm}`);
        if (!exists(norm)) { errors.push(`${rel}: file not found: ${norm}`); continue; }
        if (entry && typeof entry === "object" && entry.sha256) {
          const got = sha256(fs.readFileSync(abs(norm)));
          if (got !== entry.sha256) errors.push(`${rel}: hash mismatch for ${norm}`);
        }
      }
    }
  });
}

run("secrets", (errors) => {
  const textExt = /\.(md|json|jsonl|txt|csv|tsv|ya?ml|mjs|js)$/i;
  for (const p of listFiles(CORPUS)) {
    const rel = path.relative(ROOT, p).replace(/\\/g, "/");
    if (rel.startsWith("corpus/validation/")) continue;
    const base = path.basename(p);
    if (/^\.env/i.test(base) || base === ".tavily_key" || /^id_(rsa|ed25519)$/i.test(base)) {
      errors.push(`secret-like filename: ${rel}`);
    }
    // Chave privada: todo arquivo, qualquer extensão (.pem, .key, sem extensão).
    const raw = fs.readFileSync(p, "latin1");
    if (/-----BEGIN (?:RSA |EC |DSA |OPENSSH |ENCRYPTED )?PRIVATE KEY-----/.test(raw)) errors.push(`private key in ${rel}`);
    if (!textExt.test(p)) continue;
    const text = fs.readFileSync(p, "utf8");
    if (/\bsk-[A-Za-z0-9]{20,}\b/.test(text) || /\bghp_[A-Za-z0-9]{20,}\b/.test(text) || /\bgithub_pat_[A-Za-z0-9_]{20,}\b/.test(text) || /\btvly-[A-Za-z0-9]{20,}\b/.test(text)) {
      errors.push(`token-like string in ${rel}`);
    }
    if (/\b(?:SUPABASE_SERVICE_ROLE_KEY|OPENAI_API_KEY|ANTHROPIC_API_KEY|TAVILY_API_KEY)\s*=/.test(text)) {
      errors.push(`API key assignment in ${rel}`);
    }
  }
});

console.log(JSON.stringify(result, null, 2));
process.exit(result.ok ? 0 : 1);
