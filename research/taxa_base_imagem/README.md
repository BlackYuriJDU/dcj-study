# Taxa de base pareada da colocalização com imagem — como reproduzir

Relatório: `RELATORIO_TAXA_BASE.md`. Pré-registro: `PRE_REGISTRO.md` (SHA-256 em `PRE_REGISTRO.sha256`).

Os arquivos do Open Targets somam cerca de 15 GB e não ficam no repositório; os scripts de redução leem uma parte por vez e guardam só o necessário (cerca de 4 GB). Memória: 15 GB bastam.

```bash
cd research/taxa_base_imagem
pip install -r ../teste_covid_aim2/requirements.txt   # pandas, pyarrow, statsmodels, scipy
B=https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output
W=/tmp/ot; mkdir -p $W/coloc $W/csv $W/study $W/saida
curl -s -o $W/cs.parquet $B/credible_set/00000000.parquet
curl -s -o $W/study/00000000.parquet $B/study/00000000.parquet
curl -s -o $W/study/00000001.parquet $B/study/00000001.parquet
python -I scripts/reduz_credible_set.py $W/cs.parquet $W/cs_gwas.parquet
curl -s $B/colocalisation/ | grep -oE 'part-[0-9]+-[a-f0-9-]+-c000\.zstd\.parquet' | sort -u |
  xargs -P 8 -I{} python -I scripts/reduz_coloc.py $B/colocalisation/{} $W/coloc/{}
curl -s $B/credible_set_variant/ | grep -oE '[0-9a-f]{8}\.parquet' | sort -u |
  xargs -P 8 -I{} python -I scripts/reduz_credible_set_variant.py $B/credible_set_variant/{} $W/csv/{} $W/cs_gwas.parquet
python -I scripts/taxa_base.py $W/cs_gwas.parquet $W/csv $W/coloc $W/study $W/saida      # resumo_taxa_base.txt, estudos_imagem.tsv
python -I scripts/sens_estudo.py $W/saida/universo.parquet dados/resumo_sens_estudo.txt
python -I scripts/poshoc.py $W/saida/universo.parquet $W/cs_gwas.parquet $W/coloc $W/study $W/saida/estudos_imagem.tsv dados/resumo_poshoc.txt
```

Os SHA-256 conferidos em 2026-12-11 estão em `dados/proveniencia.tsv`. Uma nova release do Open Targets muda os números; a 26.12 é a usada aqui.
