import { unquote } from "./lib.mjs";

export function parseFrontmatter(text) {
  const lines = text.split(/\r?\n/);
  if (lines[0]?.trim() !== "---") return null;
  let end = -1;
  for (let i = 1; i < lines.length; i++) {
    if (lines[i].trim() === "---") { end = i; break; }
  }
  if (end < 0) return null;
  const obj = {};
  let key = null;
  for (let i = 1; i < end; i++) {
    const line = lines[i];
    if (!line.trim()) continue;
    const m = line.match(/^([A-Za-z_]+):\s*(.*)$/);
    if (m) {
      key = m[1];
      const val = m[2].trim();
      obj[key] = val === "[]" || val === "" ? [] : unquote(val);
      continue;
    }
    const li = line.match(/^\s*-\s+(.*)$/);
    if (li && key) {
      if (!Array.isArray(obj[key])) obj[key] = [];
      obj[key].push(unquote(li[1]));
    }
  }
  return obj;
}

export function parseIndex(text) {
  const rows = [];
  for (const line of text.split(/\r?\n/)) {
    const m = line.match(/^\|\s*\[`([^`]+)`\]\(([^)]+)\)\s*\|\s*(public|simulated|real)\s*\|\s*(planned|active|done)\s*\|/);
    if (m) rows.push({ id: m[1], link: m[2], track: m[3], status: m[4] });
  }
  return rows;
}

export function parseJsonBlocks(text) {
  const out = [];
  const re = /```json\s*([\s\S]*?)```/g;
  let m;
  while ((m = re.exec(text))) {
    const parsed = JSON.parse(m[1]);
    if (Array.isArray(parsed)) out.push(...parsed);
    else out.push(parsed);
  }
  return out;
}

export function parseTableSection(text, heading) {
  const lines = text.split(/\r?\n/);
  const escaped = heading.replace(/[.*+?^${}()|[\]\\]/g, "\\$&");
  const headingRe = new RegExp("^##\\s+" + escaped + "\\s*$", "i");
  let start = -1;
  for (let i = 0; i < lines.length; i++) {
    if (headingRe.test(lines[i].trim())) { start = i; break; }
  }
  if (start < 0) return null;
  let end = lines.length;
  for (let i = start + 1; i < lines.length; i++) {
    if (/^##\s+/.test(lines[i].trim())) { end = i; break; }
  }
  const rows = [];
  for (let i = start + 1; i < end; i++) {
    const line = lines[i].trim();
    if (!line.startsWith("|")) continue;
    if (/^\|[\s:|-]+\|$/.test(line)) continue;
    const cells = line.split("|").slice(1, -1).map((c) => c.trim());
    if (!cells.length || cells[0].toLowerCase() === "number_id") continue;
    rows.push(cells);
  }
  return rows;
}
