"""Gera a lista de CpGs a recortar das matrizes do GEO: os 38 do classificador (dados/cpgs38.txt) mais os 333 da
referência EpiDISH centDHSbloodDMC.m (necessários à deconvolução celular).
Uso: python gera_lista_cpgs.py dados/cpgs38.txt centDHSbloodDMC.m.rda cpgs_alvo.txt"""
import sys, rdata
cg38, rda, out = sys.argv[1:4]
ref = rdata.conversion.convert(rdata.parser.parse_file(rda))['centDHSbloodDMC.m'].to_pandas()
alvo = sorted(set(open(cg38).read().split()) | set(ref.index))
open(out, 'w').write('\n'.join(alvo) + '\n'); print(out, len(alvo), 'CpGs')
