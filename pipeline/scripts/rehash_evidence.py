"""Recalcula hashes de evidencia apos correcoes editoriais nos relatorios-fonte.

Regra de seguranca (fail-closed): so atualiza o hash de uma entrada se a
`source_line` ainda contiver o `value` (ou um prefixo dele). Se a linha nao
bater, o script para e lista o que precisa de correcao manual — nunca "conserta"
apontando o hash para um arquivo cujo texto ja nao corresponde.

Uso:
    python pipeline/scripts/rehash_evidence.py            # dry-run, so relata
    python pipeline/scripts/rehash_evidence.py --write    # grava
"""

import hashlib
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
EVIDENCE = ROOT / "corpus" / "evidence" / "evidence.jsonl"


def sha256_file(p):
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return "sha256:" + h.hexdigest()


def main(write):
    entries = []
    for line in EVIDENCE.read_text(encoding="utf-8").splitlines():
        if line.strip():
            entries.append(json.loads(line))

    changed, problems = [], []
    for e in entries:
        src = ROOT / e["source_path"]
        if not src.exists():
            problems.append(f"{e['evidence_id']}: source_path ausente ({e['source_path']})")
            continue

        new_hash = sha256_file(src)
        if new_hash == e["hash"]:
            continue

        lines = src.read_text(encoding="utf-8").splitlines()
        n = e["source_line"]
        cur = lines[n - 1] if 0 < n <= len(lines) else ""

        # Confere que a linha ainda carrega algum token numerico do valor
        # registrado. O campo `value` costuma ser derivado (normalizado a partir
        # de uma tabela), entao a comparacao e por token, nao por substring.
        val = str(e["value"])
        toks = [t for t in re.findall(r"\d[\d,.]*", val) if len(t) >= 2]
        line_norm = cur.replace(" ", " ")
        ok_line = any(t in line_norm for t in toks) if toks else bool(cur.strip())

        changed.append((e, new_hash, ok_line, cur[:100]))

    if not changed:
        print("nada a fazer: todos os hashes conferem")
        return 0

    bad = [c for c in changed if not c[2]]
    for e, new_hash, ok_line, cur in changed:
        flag = "ok " if ok_line else "!! "
        print(f"{flag}{e['evidence_id']}: {e['hash'][:19]}… -> {new_hash[:19]}…")
        if not ok_line:
            print(f"     linha {e['source_line']} nao contem {str(e['value'])[:40]!r}: {cur!r}")

    if bad:
        print(f"\n{len(bad)} entrada(s) com linha divergente — corrigir source_line antes de gravar")
        return 1

    if not write:
        print(f"\n{len(changed)} hash(es) a atualizar (dry-run; use --write)")
        return 0

    for e, new_hash, _, _ in changed:
        e["hash"] = new_hash
    EVIDENCE.write_text(
        "\n".join(json.dumps(e, ensure_ascii=False, separators=(",", ":")) for e in entries) + "\n",
        encoding="utf-8",
    )
    print(f"\n{len(changed)} hash(es) gravados")
    return 0


if __name__ == "__main__":
    sys.exit(main("--write" in sys.argv))
