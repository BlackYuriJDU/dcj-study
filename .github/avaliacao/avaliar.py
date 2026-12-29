"""Roda o revisor sobre um caso local, sem PR. avaliar.py <motor> <agente|-> <head> <saida.json>"""
import json, os, subprocess, sys
motor, agente, raiz, saida = sys.argv[1:5]
sys.dont_write_bytecode = True
sys.path.insert(0, motor)
import revisor as r

def git(*a):
    return subprocess.run(["git", "-C", raiz, *a], capture_output=True, text=True, check=True).stdout

arquivos = []
for linha in git("diff", "--cached", "--no-renames", "--name-status").splitlines():
    st, nome = linha.split("\t")
    p = git("diff", "--cached", "--no-renames", "--", nome)
    a = {"filename": nome, "status": {"A": "added", "M": "modified", "D": "removed"}[st]}
    i = p.find("\n@@")
    if i >= 0:
        a["patch"] = p[i + 1:].rstrip("\n")
    arquivos.append(a)
chave = os.environ["OPENCODE_API_KEY"]
print("cota:", r.cota_estourada(chave, 80), flush=True)
texto = open(agente, encoding="utf-8").read() if agente != "-" else "Sem missao especifica: faca uma revisao geral."
nome_anexo = "agente.md" if "agente.md" in r.PROCURAR else "regras.md"
lotes, sobra, nomes, corte = r.montar_lotes(raiz, arquivos)
bruto = []
original = r.tentar
def tentar(m, pedido, anexos, k):
    x = original(m, pedido, anexos, k)
    bruto.append({"modelo": m, "tipo": k, "resposta": x})
    return x
r.tentar = tentar
modelos = ["opencode-go/kimi-k3.1-pro#high", "opencode-go/glm-5.3#high"]
todos = []; desc = 0; falhas = []
for i, lote in enumerate(lotes, 1):
    ctx = (f"# Pull request\nTitulo: {os.environ['TITULO']}\nDescricao:\n\n\n# Ja apontado antes (nao repita)\n- nada\n\n"
           f"# Mudados neste PR sem conteudo aqui (dados, binarios)\n- nenhum\n\n# Arquivos (parte {i} de {len(lotes)})\n\n"
           + "\n\n".join(t for _, t in lote))
    _, a, d, ok, resp, f = r.revisar_lote(modelos, "opencode-go/qwen4-max", {"contexto.md": ctx, nome_anexo: texto},
                                          {x["filename"]: x.get("patch") for x in arquivos}, "nada legivel")
    todos += a; desc += d; falhas += f
json.dump({"achados": todos, "descartados": desc, "falhas": falhas, "bruto": bruto,
           "fora": sobra, "corte": corte, "contexto": sum(len(t) for l in lotes for _, t in l)}, open(saida, "w"), ensure_ascii=False)
print(saida, "achados", len(todos), "descartados", desc, "falhas", falhas, flush=True)
