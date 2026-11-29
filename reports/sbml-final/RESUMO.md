# Validação da CRN para a entrega

A rodada final foi feita no `master` `3acf3bc`, depois dos merges dos
PRs #9, #10, #11 e #12. O [manifesto](manifest.json) registra o commit
testado, a versão da suíte e os parâmetros usados. Os resultados por caso,
incluindo o MSE, e as matrizes coincidiram com a rodada da revisão candidata
`4f17c94`.

| Resultado | CP3 (B+C) | Rodada pós-merge |
| --- | ---: | ---: |
| Passou | 354 | 459 |
| Falhou | 180 | 75 |
| Não suportado | 1.289 | 1.289 |
| Total | 1.823 | 1.823 |

Os 354 aprovados no CP3 passaram novamente, e mais 105 casos passaram.
A diferença inclui as alterações integradas desde o CP3. Os totais
também reproduzem os números informados no PR #9.

As duas rodadas usaram a SBML Test Suite 3.5.0, uma variante por caso
com preferência por L3V2 e o limite `1e-6 + 1e-4 × abs(referência)` por ponto.
Com as tolerâncias originais da suíte, 457 das 523 trajetórias comparadas
passaram. O MSE usa os pares finitos de valores nas variáveis e nos
instantes pedidos. Casos sem comparação ou sem pares finitos têm o campo
vazio. A aprovação segue a tolerância por ponto.

## Casos analisados

**00001 — aprovado.** No primeiro baseline, o importador parava na lei
cinética ao tentar resolver o símbolo do compartimento. A revisão atual
importou o modelo e comparou os valores de `S1` e `S2` em L3V2. Todos os
pontos passaram. O maior erro absoluto foi `1,86e-12` e o MSE foi
`1,64e-25`. [Modelo oficial](https://github.com/sbmlteam/sbml-test-suite/blob/3.5.0/cases/semantic/00001/00001-sbml-l3v2.xml)

**00025 — não suportado.** O modelo usa `FunctionDefinition` para definir
uma função chamada na lei cinética. O filtro do testbench identifica esse
recurso e encerra o caso antes da simulação. Por isso não há MSE nem erro
máximo para esta entrada. [Descrição oficial do caso](https://github.com/sbmlteam/sbml-test-suite/blob/3.5.0/cases/semantic/00025/00025-model.m)

O `01066`, que no CP3 parava na análise de estequiometria, também passou
na rodada final, com erro absoluto máximo de `1,43e-10`.

## Tabelas e reprodução

- [Resultado por caso, com MSE](cases.csv)
- [Transições em relação ao CP3](comparacao/transicoes.csv) e [mudanças por ID](comparacao/mudancas.csv)
- [Matriz por recurso](comparacao/matriz-recursos.csv) e [por nível e versão](comparacao/matriz-nivel-versao.csv)

Casos podem ter várias tags. As contagens por recurso descrevem os casos
marcados com a tag correspondente e podem se sobrepor. A matriz de nível
e versão se refere somente às variantes selecionadas.

Para repetir, use o commit do [manifesto](manifest.json) e execute o
testbench a partir da raiz com a suíte baixada. Os comandos estão nas
[instruções do testbench](../../examples/sbml/README.md). A rodada de
DNA está em [reports/sbml-dna](../sbml-dna/RESUMO.md).
