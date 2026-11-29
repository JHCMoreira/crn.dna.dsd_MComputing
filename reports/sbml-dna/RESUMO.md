# Validação do circuito de DNA para a entrega

Rodada final do fluxo SBML → CRN → circuito de DNA (construção 4-domain de
Soloveichik et al., 2010) sobre o `master` `dd866f6`, que inclui os PRs #9
(B), #10 (D) e #11 (A). Ambiente: SBML Test Suite 3.5.0 (casos semânticos),
R 4.4.1, deSolve 1.40 (LSODA, `rtol = 1e-10`, `atol = 1e-12`) e libSBML
5.21.2.

O circuito é comparado com a referência da suíte na **mesma tolerância da
CRN**: `1e-6 + 1e-4 × abs(referência)` por ponto. Além do passou/falhou, cada
caso traz o erro relativo máximo, o MSE e o NRMSE (raiz do MSE dividida pelo
maior valor da referência), como pediu o tutor.

## Resultado

| Status no DNA | Casos |
| --- | ---: |
| Passou | 223 |
| Falhou | 32 |
| Não suportado | 1.568 |
| Total | 1.823 |

Funil da entrega: **1.823 casos → 459 passam na CRN** ([rodada final do A](../sbml-final/RESUMO.md))
**→ 228 deles podem ser traduzidos para DNA → 223 passam no DNA (97,8%)**.

- Nos 228 casos traduzíveis em que a CRN passa, o NRMSE mediano do DNA é
  `2,8e-6`, e a simulação do circuito leva cerca de 0,08 s por caso.
- Os 5 que não passam (00017, 00234, 00498, 00499, 00500) têm NRMSE entre
  `6e-5` e `3e-4`: o erro é pequeno, mas alguns pontos ficam acima da
  tolerância estrita.
- Os outros 27 casos que falham no DNA também falham na CRN; o problema está
  antes da tradução.

### Por que um caso não é suportado no DNA

| Motivo | Casos |
| --- | ---: |
| Recurso SBML fora do escopo do grupo (regras, eventos, `FunctionDefinition`…) | 1.289 |
| Lei cinética que não é ação de massas (limite do método 4-domain) | 188 |
| Modelo sem reações (só `initialAssignment`) | 48 |
| `dx_scale` diferente entre espécies (volumes ou fatores de conversão) | 16 |
| Estequiometria não inteira | 14 |
| Recusado pelo importador (vários compartimentos) | 7 |
| Mais de 2 reagentes | 6 |

## Calibração de `qmax` e `cmax`

`qmax = fator × max(ki)` e `cmax = fator × beta × material` (material inicial
mais o que as reações de formação produzem no tempo simulado). Grade de
fatores de `1e2` a `1e6`, nos 228 casos traduzíveis em que a CRN passa.

| Par de fatores (`qmax`, `cmax`) | Aprovados | Rígidos |
| --- | ---: | ---: |
| `1e4`, `1e4` | 71,1% | 0% |
| `1e5`, `1e5` | 95,2% | 3,1% |
| `1e6`, `1e6` | 71,5% | 28,1% |

- O NRMSE mediano cai cerca de 10 vezes a cada década dos dois fatores juntos
  (`3,4e-3` em `1e2` → `4,0e-7` em `1e6`): é a convergência assintótica da
  construção de Soloveichik.
- Com os dois fatores altos, o sistema fica **rígido**: as reações auxiliares
  ficam até 10¹² vezes mais rápidas que as originais, e o resolvedor não
  termina. É uma limitação da simulação, não do circuito.
- Padrão escolhido: `1e5` para os dois e, se a simulação ficar rígida,
  repetir com `qmax / 10` (usado em 8 casos).

Figuras: [erro × fator](calibracao_erro.png), [aprovados × fator](calibracao_aprovacao.png)
e [grade completa](calibracao_grade.png).

## Casos analisados

Cada figura mostra a referência (círculos), a CRN (linha cheia) e o circuito
de DNA (tracejado), com o erro do DNA num painel separado.

- [**00062**](casos/00062.png): reversível bimolecular
  (`S1 + S2 ⇄ S3 + S4`), circuito com 17 espécies e 10 reações.
- [**00007**](casos/00007.png): espécie de contorno; `S1` fica fixa também
  no circuito.
- [**01232**](casos/01232.png): reações de formação `0 → X`; o erro que cresce
  com o tempo vem do consumo dos gates.

## Tabelas e reprodução

- [Resultado por caso](dna_summary.csv), com status da CRN e do DNA, erros,
  parâmetros e motivo.
- [Calibração por caso](calibracao.csv) e [resumo por varredura](calibracao_resumo.csv).

Na raiz do repositório, com a suíte em `external/`:

```
Rscript examples/sbml/run_dna_suite.R --out=reports/sbml-dna
Rscript examples/sbml/dna_calibration.R --out=reports/sbml-dna
Rscript examples/sbml/dna_plots.R --out=reports/sbml-dna/casos
```
