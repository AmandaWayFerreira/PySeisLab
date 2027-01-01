
# Validação externa — PySeisLab × ANRAY

## Objetivo

Esta etapa de validação tem como objetivo avaliar a
concordância cinemática entre os resultados do traçador
de raios do PySeisLab e os resultados produzidos pelo ANRAY.

São investigados tempos de trânsito e trajetórias de raios
em modelos isotrópicos e anisotrópicos VTI.

## Modelos investigados

| Modelo | Descrição |
|---|---|
| ISO-1 | Meio isotrópico homogêneo |
| ISO-2 | Meio isotrópico estratificado |
| VTI-1 | Modelo estratificado com anisotropia VTI |
| VTI-2 | Modelo estratificado com anisotropia VTI |
| VTI-3 | Modelo estratificado com anisotropia VTI |
| VTI-4 | Modelo estratificado com anisotropia VTI |

## Organização dos arquivos

A tabela apresenta a estrutura completa da validação
mantida no ambiente local de desenvolvimento.
Nesta etapa, apenas a documentação e os scripts Python
são disponibilizados no GitHub.

| Diretório | Conteúdo |
|---|---|
| `models/` | Arquivos de entrada dos modelos ANRAY |
| `raw_outputs/` | Saídas originais do ANRAY |
| `scripts/` | Scripts Python de preparação e validação |
| `results/` | Resultados quantitativos originais |
| `figures/` | Figuras dos experimentos |
| `diagnostics/` | Diagnósticos numéricos |
| `reproduced/` | Resultados regenerados localmente |

O diretório `reproduced/` é criado automaticamente
pelos scripts e não é versionado pelo Git.





## Metodologia

A comparação dos tempos de trânsito considera o
afastamento efetivo calculado pelo ANRAY, em vez de
utilizar exclusivamente o afastamento solicitado.

Esse procedimento permite reduzir a influência das
diferenças geométricas sobre os resíduos de tempo.

O resíduo é definido por:

$$
e_i=1000(t_i^{PySeisLab}-t_i^{ANRAY}),
$$

em que os tempos de trânsito são expressos em segundos
e os resíduos em milissegundos.

As métricas utilizadas incluem:

- Erro absoluto médio (MAE).
- Raiz do erro quadrático médio (RMSE).
- Erro absoluto máximo.
- Erro relativo médio percentual.

Para os modelos VTI, também são realizadas comparações
geométricas das trajetórias dos raios.

## Resultado de referência

### Modelo isotrópico homogêneo

- Profundidade do refletor: 500 m.
- Velocidade da onda P: 2000 m/s.
- Número de receptores comparados: 12.

| Métrica | Resultado |
|---|---:|
| MAE (ms) | 0.00177790 |
| RMSE (ms) | 0.00207291 |
| Erro absoluto máximo (ms) | 0.00390747 |
| Erro relativo médio (%) | 0.00027472 |



A execução dos scripts requer a instalação do PySeisLab,
suas dependências e os arquivos de entrada e saída do ANRAY.

O comando abaixo pode ser executado quando esses arquivos
estiverem disponíveis na estrutura de diretórios indicada.


## Reprodução dos experimentos

A partir do diretório principal do PySeisLab, com o
pacote instalado e suas dependências disponíveis:

```bash
python validation/anray/scripts/validacao_final_isotropico.py
```

Os resultados serão armazenados em:

```text
validation/anray/reproduced/
```

Os arquivos originais não serão sobrescritos.

Essa etapa reproduz a comparação com as saídas
arquivadas do ANRAY, sem exigir uma nova execução
do programa Fortran.

## Estado da reprodutibilidade

- Os sete arquivos CSV originais foram copiados e
  verificados quanto à integridade.
- Os 12 scripts foram adaptados à nova organização
  de diretórios.
- O script de validação isotrópica homogênea foi
  executado com sucesso no Windows em 01/01/2027.
- A comparação numérica entre os resultados originais
  e regenerados permanece pendente.
- A execução dos demais scripts adaptados permanece
  pendente de verificação.
- A procedência da figura original `validacao_vti2.png`
  necessita de confirmação.

## Limitações científicas

A validação apresentada está restrita aos modelos
e às condições experimentais investigadas.

Os resultados não constituem:

- Demonstração geral de estabilidade numérica.
- Validação completa das amplitudes sísmicas.
- Validação geral do campo de ondas elásticas.
- Validação das rotinas de processamento NMO e semblance
  por comparação direta com o ANRAY.

## Contexto acadêmico

Pesquisa de doutorado em Geofísica.

Amanda Ferreira

Universidade Federal do Pará (UFPA).


## Software de referência

ANRAY — programa de traçamento de raios sísmicos
em meios isotrópicos e anisotrópicos.

Informações identificadas no cabeçalho do código-fonte:

- Versão declarada: 4.73.
- Local: Praga (Praha).
- Data: junho de 2013.
- Linguagem de programação: Fortran.
- Ambiente de execução utilizado: WSL/Ubuntu.
- Compilador utilizado: GNU Fortran (gfortran).

O ANRAY é um software independente do PySeisLab,
utilizado como referência externa para a validação
cinemática do traçamento de raios.

Seu código-fonte e seus executáveis não são
distribuídos neste repositório.

A identificação exata das configurações de compilação
associadas a cada experimento permanece como uma
pendência de documentação.

As condições de redistribuição dos arquivos relacionados
ao ANRAY ainda não foram confirmadas.


Os modelos de entrada, as saídas originais do ANRAY,
os resultados tabulados e as figuras da validação
são preservados localmente enquanto as condições
de redistribuição são verificadas.

Os scripts de validação são disponibilizados para
consulta metodológica. A reprodução integral dos
experimentos depende dos arquivos de dados ainda
não disponibilizados no repositório.
