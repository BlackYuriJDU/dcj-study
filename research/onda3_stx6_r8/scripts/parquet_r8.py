"""Leitor de uma janela genômica nos parquets do eQTL Catalogue r8 (…/eQTL/r8/sumstats/QTSxxx/QTDxxx/).

Desde 2026-09 o eQTL Catalogue publica o release 8 em parquet, sem índice tabix, fora da pasta antiga
`sumstats/`. As linhas vêm ordenadas por cromossomo e posição e cada row group (~125 mil linhas) traz o mínimo e
o máximo da posição, então dá para baixar só os row groups da janela (alguns MB em vez de GB). O cromossomo não
tem estatística no rodapé: é lido nos row groups candidatos.

Precisa de pyarrow (não está no requirements.txt; só este download usa). Os caches gerados são versionados e as
análises e testes não precisam dele."""
import http.client
import io
import time
import urllib.error
import urllib.request

BASE = "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/r8/sumstats"
COLUNAS = ["molecular_trait_id", "chromosome", "position", "ref", "alt", "pvalue", "beta", "se", "maf", "an",
           "gene_id", "rsid"]


class ArquivoHTTP(io.RawIOBase):
    """Arquivo remoto só de leitura por HTTP Range, com novas tentativas (o FTP da EBI derruba conexões)."""

    def __init__(self, url, tentativas=8):
        self.url, self.tentativas, self.pos, self.baixado = url, tentativas, 0, 0
        cab, _ = self._faixa(0, 0)
        self.tamanho = int(cab["Content-Range"].split("/")[1])
        self.modificado = cab.get("Last-Modified", "")

    def _faixa(self, a, b):
        """Bytes a..b, retomando do ponto em que a conexão caiu; só conta tentativa quando nada chegou."""
        partes, i, falhas, erro, cab = [], a, 0, None, None
        while i <= b:
            if falhas >= self.tentativas:
                raise OSError(f"{self.url}: {erro}")
            try:
                req = urllib.request.Request(self.url, headers={"Range": f"bytes={i}-{b}"})
                with urllib.request.urlopen(req, timeout=60) as r:
                    if r.status != 206:
                        raise OSError(f"servidor ignorou Range (HTTP {r.status})")
                    cab = r.headers
                    try:
                        d = r.read()
                    except http.client.IncompleteRead as e:
                        d, erro = e.partial, e
            except urllib.error.HTTPError as e:
                if e.code == 404:
                    raise
                d, erro = b"", e
            except (OSError, http.client.HTTPException) as e:
                d, erro = b"", e
            partes.append(d)
            i += len(d)
            if i <= b:
                falhas = 0 if d else falhas + 1
                time.sleep(1 + falhas)
        return cab, b"".join(partes)

    def seekable(self):
        return True

    def readable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, o, w=0):
        self.pos = o if w == 0 else self.pos + o if w == 1 else self.tamanho + o
        return self.pos

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.tamanho - self.pos
        n = min(n, self.tamanho - self.pos)
        if n <= 0:
            return b""
        _, d = self._faixa(self.pos, self.pos + n - 1)
        self.pos += n
        self.baixado += n
        return d

    def readinto(self, buf):
        d = self.read(len(buf))
        buf[:len(d)] = d
        return len(d)


def url(qts, qtd, tipo="all"):
    return f"{BASE}/{qts}/{qtd}/{qtd}.{tipo}.parquet"


def ler_janela(qts, qtd, cromossomo, ini, fim, tipo="all", colunas=None):
    """Linhas (dicts) com ini <= position <= fim no cromossomo. Devolve (linhas, info do arquivo)."""
    import pyarrow.compute as pc
    import pyarrow.parquet as pq
    arq = ArquivoHTTP(url(qts, qtd, tipo))
    pf = pq.ParquetFile(arq)
    nomes = pf.schema_arrow.names
    ip = nomes.index("position")
    cand = []
    for i in range(pf.metadata.num_row_groups):
        st = pf.metadata.row_group(i).column(ip).statistics
        # um row group na virada de cromossomo tem max < início do anterior; min/max ainda delimitam as posições
        if st is None or not st.has_min_max or (st.min <= fim and st.max >= ini):
            cand.append(i)
    linhas, ultimo = [], None
    for i in cand:
        if ultimo is not None and i != ultimo + 1:
            break  # cada cromossomo é contíguo no arquivo: a janela já foi lida inteira
        cr = pf.read_row_group(i, columns=["chromosome"]).column(0)
        if cromossomo not in set(pc.unique(cr).to_pylist()):
            if ultimo is not None:
                break
            continue
        ultimo = i
        t = pf.read_row_group(i, columns=[c for c in (colunas or COLUNAS) if c in nomes])
        m = pc.and_(pc.equal(t["chromosome"], cromossomo),
                    pc.and_(pc.greater_equal(t["position"], ini), pc.less_equal(t["position"], fim)))
        linhas += t.filter(m).to_pylist()
    return linhas, {"url": arq.url, "tamanho": arq.tamanho, "modificado": arq.modificado,
                    "row_groups_lidos": len(cand), "bytes_baixados": arq.baixado}
