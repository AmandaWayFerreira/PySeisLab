
# PySeisLab

![Python](https://img.shields.io/badge/Python-3.12-blue)
![Tests](https://img.shields.io/badge/tests-245%20passed-brightgreen)
![Status](https://img.shields.io/badge/status-under%20development-orange)

## Apresentação

**PySeisLab** é uma biblioteca Python em desenvolvimento para modelagem geológica, traçamento de raios sísmicos, geração de dados sísmicos sintéticos e processamento sísmico em meios isotrópicos e anisotrópicos VTI (*Vertical Transverse Isotropy*).

O projeto é desenvolvido no contexto de uma pesquisa de doutorado em Geofísica na Universidade Federal do Pará (UFPA).

Seu objetivo é fornecer uma estrutura computacional modular para a geração de dados sísmicos sintéticos em ambientes controlados, permitindo investigar a influência das propriedades físicas e dos parâmetros anisotrópicos sobre os tempos de trânsito e o processamento sísmico.

---

## Funcionalidades implementadas

### Modelagem geológica

- Definição de materiais isotrópicos e VTI.
- Propriedades elásticas dos materiais.
- Construção de interfaces horizontais e inclinadas.
- Representação de camadas geológicas.
- Construção de modelos geológicos estratificados.
- Definição dos parâmetros de anisotropia de Thomsen.

### Aquisição sísmica

- Representação de fontes e receptores.
- Construção de pares fonte-receptor.
- Cálculo de offsets e pontos médios.
- Construção de geometrias de aquisição CMP.

### Propagação de ondas

- Cálculo dos parâmetros elásticos.
- Equação de Christoffel.
- Velocidades de fase em meios VTI.
- Velocidades de grupo.
- Vetores de vagarosidade.
- Investigação da propagação de ondas em meios anisotrópicos.

### Traçamento de raios

- Traçamento de raios em meios isotrópicos.
- Reflexões em interfaces horizontais e inclinadas.
- Traçamento em meios isotrópicos estratificados.
- Traçamento em meios VTI homogêneos.
- Traçamento em modelos estratificados contendo camadas isotrópicas e VTI.
- Determinação numérica do parâmetro do raio pelo método da bisseção.
- Cálculo de trajetórias e tempos de trânsito.

### Modelagem sísmica sintética

- Cálculo de coeficientes de reflexão acústica.
- Geração de wavelets de Ricker.
- Geração de traços sísmicos sintéticos.
- Geração de gathers CMP isotrópicos.
- Geração de gathers CMP em modelos contendo camadas VTI.
- Modelagem de múltiplos eventos de reflexão primária.

### Processamento sísmico

- Correção NMO hiperbólica.
- Interpolação de traços sísmicos.
- Análise de semblance convencional.
- Análise de semblance com janelas temporais.
- Construção de painéis de velocidade.
- Identificação de máximos de semblance.
- Estudos de sensibilidade ao offset e à janela temporal.

---

## Fundamentação matemática

### Traçamento de raios isotrópico

Para meios horizontalmente estratificados, o parâmetro do raio é definido pela Lei de Snell:

$$
p=\frac{\sin\theta_i}{V_i}.
$$

O afastamento fonte-receptor pode ser expresso como:

$$
x(p)=2\sum_i
\frac{h_i pV_i}
{\sqrt{1-(pV_i)^2}}.
$$

O parâmetro do raio é determinado numericamente pela solução da equação:

$$
F(p)=x(p)-x_{\mathrm{alvo}}=0.
$$

O PySeisLab utiliza o método da bisseção para resolver esse problema nos solvers estratificados implementados.

Após a determinação de $p$, o tempo de trânsito é calculado por:

$$
t(p)=2\sum_i
\frac{h_i}
{V_i\sqrt{1-(pV_i)^2}}.
$$

### Propagação em meios VTI

A descrição dos materiais VTI utiliza os parâmetros:

- $V_{P0}$: velocidade vertical da onda P;
- $V_{S0}$: velocidade vertical da onda S;
- $\rho$: densidade;
- $\epsilon$: parâmetro de anisotropia;
- $\delta$: parâmetro de anisotropia.

As velocidades de fase são determinadas a partir da equação de Christoffel:

$$
\left(\Gamma_{ik}-\rho v^2\delta_{ik}\right)u_k=0,
$$

em que:

$$
\Gamma_{ik}=C_{ijkl}n_jn_l.
$$

O traçamento de raios considera a distinção entre as direções de fase e de grupo.

Para modelos horizontalmente estratificados, a componente horizontal da vagarosidade é conservada:

$$
p=\frac{\sin\theta}{V_{\mathrm{fase}}(\theta)}.
$$

O método da bisseção é empregado na determinação numérica do parâmetro do raio e do ângulo de fase nos solvers VTI implementados.

### Modelagem sísmica sintética

Os eventos sísmicos são representados por wavelets de Ricker:

$$
w(\tau)=
\left(1-2\pi^2f^2\tau^2\right)
e^{-\pi^2f^2\tau^2}.
$$

Um gather CMP sintético pode ser representado por:

$$
A(t,x)=\sum_i R_i(x)w[t-t_i(x)].
$$

Nessa expressão:

- $t_i(x)$ representa o tempo de trânsito;
- $R_i(x)$ representa o peso de amplitude do evento;
- $w(t)$ representa a wavelet;
- $x$ representa o offset fonte-receptor.

Na implementação atual, as amplitudes são simplificadas, podendo utilizar coeficientes de reflexão acústica em incidência normal ou pesos de amplitude prescritos.

---

## Fluxo computacional

```text
Modelo geológico
       |
       v
Propriedades isotrópicas ou VTI
       |
       v
Geometria de aquisição CMP
       |
       v
Traçamento de raios
       |
       v
Tempos de trânsito
       |
       v
Geração de eventos sísmicos
       |
       v
Gather CMP sintético
       |
       v
Correção NMO e análise de semblance
       |
       v
Análise de velocidades
```

---

## Arquitetura do projeto

```text
PySeisLab/
|
|-- src/
|   `-- pyseislab/
|       |-- acquisition/
|       |-- core/
|       |-- elastic/
|       |-- geology/
|       |-- io/
|       |-- processing/
|       |-- raytracing/
|       |-- synthetic/
|       |-- utils/
|       |-- visualization/
|       `-- wavelets/
|
|-- experiments/
|-- tests/
|-- validation/
|   `-- anray/
|       |-- models/
|       |-- raw_outputs/
|       |-- scripts/
|       |-- results/
|       |-- figures/
|       `-- diagnostics/
|
|-- pyproject.toml
|-- .gitignore
`-- README.md
```

A arquitetura modular permite desenvolver, testar e validar separadamente os componentes da biblioteca.

---

## Validação científica

A estratégia de validação do PySeisLab está organizada em três níveis.

### 1. Validação analítica

Comparação dos resultados numéricos com soluções analíticas conhecidas.

Para um meio isotrópico homogêneo com refletor horizontal:

$$
t(x)=\frac{\sqrt{4h^2+x^2}}{V}.
$$

Também são considerados casos de referência relacionados à Lei de Snell, às propriedades elásticas e ao limite isotrópico dos materiais VTI.

### 2. Validação numérica

Comparação com soluções numéricas de referência e investigação da consistência dos algoritmos implementados.

Os experimentos incluem:

- Validação de tempos de trânsito.
- Validação de velocidades de fase e de grupo.
- Investigação do limite isotrópico.
- Comparação entre aproximações de tempo de trânsito.
- Análise da sensibilidade aos parâmetros anisotrópicos.
- Estudos de sensibilidade da análise de semblance.

### 3. Validação externa com o ANRAY

O traçador de raios do PySeisLab foi comparado com resultados produzidos pelo programa ANRAY.

Foram considerados seis modelos:

| Modelo | Características |
|---|---|
| ISO-1 | Meio isotrópico homogêneo |
| ISO-2 | Meio isotrópico estratificado |
| VTI-1 | Modelo estratificado com anisotropia VTI |
| VTI-2 | Modelo estratificado com anisotropia VTI |
| VTI-3 | Modelo estratificado com anisotropia VTI |
| VTI-4 | Modelo estratificado com anisotropia VTI |

Os experimentos incluem comparações de tempos de trânsito e, para os modelos VTI investigados, comparações geométricas das trajetórias dos raios.

Para a comparação dos tempos de trânsito, utiliza-se o afastamento efetivo calculado pelo ANRAY, reduzindo a influência das diferenças entre os afastamentos solicitados e efetivamente alcançados.

### Resultado de referência

Para o modelo isotrópico homogêneo, foram obtidos os seguintes resultados:

| Métrica | Resultado |
|---|---:|
| Receptores comparados | 12 |
| MAE (ms) | 0.00177790 |
| RMSE (ms) | 0.00207291 |
| Erro absoluto máximo (ms) | 0.00390747 |
| Erro relativo médio (%) | 0.00027472 |

![Validação isotrópica](validation/anray/figures/validacao_final_isotropico.png)

Os resultados indicam elevada concordância cinemática entre os dois traçadores para o modelo investigado.

Os arquivos da validação estão organizados em:

[validation/anray/](validation/anray/)

A validação externa está restrita aos modelos e às condições experimentais investigadas. Esses resultados não constituem uma demonstração geral de estabilidade numérica nem uma validação completa das amplitudes sísmicas.

---

## Experimentos numéricos

O diretório `experiments/` contém scripts destinados à investigação científica, à visualização e à avaliação dos algoritmos.

Entre os experimentos disponíveis estão:

| Experimento | Script |
|---|---|
| CMP sintético isotrópico | `plot_synthetic_cmp.py` |
| CMP sintético VTI | `plot_vti_cmp.py` |
| Comparação CMP isotrópico e VTI | `compare_three_layer_iso_vti_cmp.py` |
| Comparação entre ray tracing e NMO | `study_nmo_vs_ray.py` |
| Velocidades de fase VTI | `plot_vti_phase_velocity.py` |
| Aproximações de tempo de trânsito VTI | `compare_layered_vti_approximations.py` |
| Sensibilidade à anisotropia | `vti_anisotropy_sensitivity.py` |
| Correção NMO | `plot_nmo_correction.py` |
| Painel de semblance | `plot_semblance_panel.py` |
| Sensibilidade da janela de semblance | `semblance_window_sensitivity.py` |

Esses experimentos permanecem separados dos componentes centrais da biblioteca.

### Exemplo de análise de semblance

![Painel de semblance](experiments/results/semblance/semblance_m1.png)

### Sensibilidade à anisotropia

![Erros das aproximações de tempo de trânsito](experiments/results/sensitivity/rmse_vs_eta.png)

---

## Testes automatizados

O PySeisLab utiliza o framework `pytest` para verificar seus componentes computacionais.

Os testes abrangem:

- Propriedades elásticas.
- Modelagem geológica.
- Geometria de aquisição.
- Equação de Christoffel.
- Velocidades de fase e de grupo.
- Traçamento de raios isotrópico e VTI.
- Tempos de trânsito.
- Refletividade acústica.
- Wavelets de Ricker.
- Geração de traços e gathers CMP.
- Correção NMO.
- Análise de semblance.

Última execução registrada em 01/01/2027:

```text
245 passed in 8.46s
```

Para executar os testes:

```bash
python -m pytest -q
```

A aprovação dos testes automatizados representa a verificação dos casos implementados, não uma garantia de validade para todas as configurações geológicas possíveis.

---

## Instalação para desenvolvimento

### Clonar o repositório

```bash
git clone https://github.com/AmandaWayFerreira/PySeisLab.git
cd PySeisLab
```

### Criar um ambiente virtual

```bash
python -m venv .venv
```

### Ativar no Windows

```powershell
.venv\Scripts\Activate.ps1
```

### Ativar no Linux

```bash
source .venv/bin/activate
```

### Instalar a biblioteca

```bash
python -m pip install -e .
```

### Instalar as ferramentas de testes e visualização

```bash
python -m pip install pytest matplotlib
```

### Executar os testes

```bash
python -m pytest -q
```

### Executar um exemplo

```bash
python experiments/plot_synthetic_cmp.py
```

---

## Limitações atuais

O PySeisLab é uma biblioteca de pesquisa em desenvolvimento.

As principais limitações da implementação atual são:

- Modelagem sísmica predominantemente cinemática.
- Ausência de solução completa da equação da onda.
- Concentração em reflexões primárias P-P.
- Modelagem simplificada das amplitudes.
- Ausência de modelagem geral de ondas convertidas.
- Ausência de modelagem geral de reflexões múltiplas.
- Atenuação e espalhamento geométrico não completamente representados.
- Ausência de modelagem AVO completa.
- Validação externa restrita aos modelos investigados.
- Estimação automática de parâmetros anisotrópicos ainda em desenvolvimento.

Portanto, o PySeisLab não deve ser interpretado como um simulador completo do campo de ondas elásticas.

---

## Roteiro de desenvolvimento

### Funcionalidades implementadas

- [x] Arquitetura modular em Python.
- [x] Modelagem geológica.
- [x] Geometria de aquisição CMP.
- [x] Traçamento de raios isotrópico.
- [x] Traçamento de raios VTI.
- [x] Geração de CMP sintético isotrópico.
- [x] Geração de CMP sintético VTI.
- [x] Correção NMO convencional.
- [x] Análise de semblance convencional.
- [x] Validação analítica.
- [x] Validação numérica.
- [x] Validação externa com o ANRAY.
- [x] Testes automatizados.

### Próximas etapas

- [ ] Implementação e avaliação de semblance não hiperbólica.
- [ ] Implementação de aproximações de Padé para tempos de trânsito.
- [ ] Implementação do Very Fast Simulated Annealing (VFSA).
- [ ] Estimação automática da velocidade NMO.
- [ ] Estimação automática do parâmetro de anelipticidade.
- [ ] Avaliação da sensibilidade e resolução dos parâmetros estimados.
- [ ] Comparação entre diferentes aproximações de tempo de trânsito.
- [ ] Desenvolvimento de rotinas de empilhamento.
- [ ] Ampliação da documentação científica.
- [ ] Ampliação dos testes de reprodutibilidade.

---

## Direção da pesquisa

O desenvolvimento do PySeisLab está orientado para dois eixos científicos complementares.

### Desenvolvimento e validação computacional

Construção de uma biblioteca Python para modelagem sísmica sintética baseada em traçamento de raios, com validação analítica, numérica e externa.

### Estimação automática de parâmetros anisotrópicos

Investigação de metodologias para estimar automaticamente os parâmetros:

$$
V_{\mathrm{NMO}}
\quad \mathrm{e} \quad
\eta.
$$

A estratégia de pesquisa prevê combinar:

- Dados CMP sintéticos.
- Aproximações de tempo de trânsito não hiperbólicas.
- Aproximações de Padé.
- Análise de semblance.
- Very Fast Simulated Annealing (VFSA).

O objetivo é investigar a precisão e a eficiência dessas metodologias em modelos geológicos com parâmetros conhecidos.

---

## Autoria e contexto acadêmico

**Amanda Ferreira**

Programa de Pós-Graduação em Geofísica  
Instituto de Geociências  
Universidade Federal do Pará (UFPA)  
Brasil

---

## Estágio de desenvolvimento

**PySeisLab é um projeto de pesquisa científica em desenvolvimento ativo.**

Novas funcionalidades, experimentos, validações e melhorias na documentação serão incorporados progressivamente.
