# PySeisLab

**PySeisLab** é uma biblioteca Python em desenvolvimento para modelagem geológica, traçamento de raios sísmicos e geração de dados sísmicos sintéticos.

O projeto está sendo desenvolvido como uma estrutura modular para o estudo de fluxos de modelagem e processamento sísmico, começando por meios isotrópicos estratificados e, posteriormente, avançando para meios anisotrópicos VTI.

A implementação atual integra modelos geológicos, geometria de aquisição CMP, cálculo de tempos de trânsito baseado em traçamento de raios, refletividade acústica, wavelets de Ricker e geração de gathers CMP sintéticos.

---

## Estado atual

A etapa atual de desenvolvimento está concentrada em **meios isotrópicos horizontalmente estratificados**.

Atualmente, a biblioteca permite:

- construir modelos geológicos compostos por camadas e interfaces;
- definir propriedades físicas como velocidade da onda P (`Vp`), velocidade da onda S (`Vs`) e densidade (`rho`);
- representar fontes e receptores;
- construir geometrias de aquisição CMP;
- calcular offsets e pontos médios;
- realizar traçamento de raios em meios isotrópicos horizontalmente estratificados;
- determinar numericamente o parâmetro do raio;
- calcular tempos de trânsito;
- validar casos selecionados por meio de soluções analíticas;
- comparar tempos obtidos pelo ray tracing com a aproximação NMO;
- calcular coeficientes de reflexão acústica;
- gerar wavelets de Ricker;
- gerar traços sísmicos sintéticos;
- gerar gathers CMP sintéticos;
- visualizar dados como imagem de amplitudes e wiggle traces;
- validar os componentes por meio de testes automatizados com `pytest`.

No marco atual do desenvolvimento:

```text
148 testes passando
```

---

## Fluxo geral

O fluxo atual de modelagem sintética pode ser representado por:

```text
Modelo geológico
       |
       v
Aquisição CMP
       |
       v
Traçamento de raios
       |
       v
Tempos de trânsito
       |
       v
Refletividade acústica
       |
       v
Wavelet de Ricker
       |
       v
Traços sintéticos
       |
       v
Gather CMP sintético
```

Matematicamente:

$$
\text{EarthModel}+\text{CMP}
\rightarrow
t_i(x)
\rightarrow
R_i
\rightarrow
A(t,x)
$$

---

## Arquitetura do projeto

O PySeisLab utiliza uma arquitetura modular.

```text
pyseislab/
|
|-- elastic/
|   `-- propriedades dos materiais
|
|-- geology/
|   |-- geometrias
|   |-- interfaces
|   |-- camadas
|   `-- EarthModel
|
|-- acquisition/
|   |-- fontes
|   |-- receptores
|   |-- pares fonte-receptor
|   `-- aquisição CMP
|
|-- raytracing/
|   `-- algoritmos de traçamento de raios isotrópicos
|
|-- synthetic/
|   |-- modelagem de tempos de trânsito
|   |-- refletividade
|   |-- wavelets de Ricker
|   |-- traços sintéticos
|   `-- gathers CMP sintéticos
|
`-- processing/
    `-- algoritmos de processamento sísmico
```

Essa organização permite que os diferentes componentes sejam desenvolvidos, testados e validados separadamente.

---

## Modelo geológico

O modelo geológico é construído a partir de interfaces, camadas e propriedades dos materiais.

Cada material pode conter:

- velocidade da onda P, \(V_P\);
- velocidade da onda S, \(V_S\);
- densidade, \(\rho\).

O experimento sintético atual utiliza um modelo de três camadas:

| Camada | Espessura | Vp (m/s) | Vs (m/s) | Densidade (kg/m³) |
|---|---:|---:|---:|---:|
| 1 | 500 m | 2000 | 1000 | 2200 |
| 2 | 500 m | 2500 | 1250 | 2300 |
| 3 | 500 m | 3000 | 1500 | 2400 |

A espessura de uma camada é determinada pela diferença entre as profundidades das interfaces inferior e superior:

$$
h_i=z_{\mathrm{base}}-z_{\mathrm{topo}}
$$

No fluxo sintético P–P atual, \(V_P\) participa diretamente da cinemática dos raios, enquanto \(V_P\) e a densidade são utilizadas para calcular a impedância acústica.

---

## Aquisição CMP

O PySeisLab contém objetos que representam fontes sísmicas, receptores, pares fonte-receptor e gathers CMP.

Para um ponto médio comum \(m\) e um offset fonte-receptor \(x\), as coordenadas da fonte e do receptor são:

$$
x_S=m-\frac{x}{2}
$$

e

$$
x_R=m+\frac{x}{2}.
$$

O exemplo atual utiliza:

```text
Midpoint CMP = 1500 m
Offsets      = 0 a 2000 m
Espaçamento  = 50 m
Número       = 41 traços
```

Todos os pares fonte-receptor compartilham o mesmo midpoint, mas apresentam offsets diferentes.

---

## Traçamento de raios isotrópico

Um dos principais componentes implementados atualmente no PySeisLab é o solver de traçamento de raios para meios isotrópicos horizontalmente estratificados.

### Parâmetro do raio

Para um raio propagando-se através de camadas isotrópicas, a Lei de Snell pode ser escrita utilizando o parâmetro do raio \(p\):

$$
p=\frac{\sin\theta_i}{V_i}
$$

Esse parâmetro é conservado ao longo das camadas atravessadas pelo raio:

$$
\frac{\sin\theta_1}{V_1}
=
\frac{\sin\theta_2}{V_2}
=
\cdots
=
p.
$$

Consequentemente, o ângulo de propagação em cada camada pode ser determinado por:

$$
\theta_i=\arcsin(pV_i).
$$

---

## Deslocamento horizontal do raio

Para uma camada de espessura \(h_i\), o deslocamento horizontal de um trecho do raio é:

$$
\Delta x_i=h_i\tan\theta_i.
$$

Para uma reflexão em um meio horizontalmente estratificado, considerando os percursos descendente e ascendente:

$$
x(p)=2\sum_i h_i\tan\theta_i.
$$

Como:

$$
\tan\theta_i=
\frac{pV_i}
{\sqrt{1-(pV_i)^2}},
$$

obtemos:

$$
x(p)
=
2\sum_i
\frac{h_i pV_i}
{\sqrt{1-(pV_i)^2}}.
$$

---

## Determinação numérica do parâmetro do raio

O usuário não precisa fornecer diretamente o parâmetro \(p\).

Ele informa o offset fonte-receptor desejado e o solver procura o valor de \(p\) que satisfaz:

$$
x(p)-x_{\mathrm{alvo}}=0.
$$

A implementação atual utiliza o método numérico da **bisseção** para determinar o parâmetro do raio.

O procedimento pode ser representado por:

```text
Offset desejado
       |
       v
Valor candidato de p
       |
       v
Ângulos nas camadas
       |
       v
Offset calculado x(p)
       |
       v
Comparação com o offset desejado
       |
       v
Atualização de p
       |
       v
Parâmetro do raio convergido
```

---

## Cálculo do tempo de trânsito

Depois de determinar o parâmetro do raio, calcula-se o tempo de propagação em cada camada.

Para um trecho do raio:

$$
\Delta t_i=
\frac{h_i}
{V_i\cos\theta_i}.
$$

Considerando os percursos descendente e ascendente:

$$
t(p)
=
2\sum_i
\frac{h_i}
{V_i\cos\theta_i}.
$$

Como:

$$
\cos\theta_i=
\sqrt{1-(pV_i)^2},
$$

o tempo pode ser escrito como:

$$
t(p)
=
2\sum_i
\frac{h_i}
{V_i\sqrt{1-(pV_i)^2}}.
$$

Assim, a sequência principal do solver é:

$$
x_{\mathrm{alvo}}
\rightarrow
p
\rightarrow
\theta_i
\rightarrow
\Delta x_i
\rightarrow
t.
$$

---

## Validação do traçamento de raios

O solver numérico é comparado com soluções analíticas conhecidas sempre que possível.

Para um meio homogêneo isotrópico contendo um refletor horizontal, o tempo analítico de reflexão é:

$$
t(x)
=
\frac{2}{V}
\sqrt{
h^2+
\left(\frac{x}{2}\right)^2
}.
$$

Esse caso fornece uma referência controlada para comparar os tempos calculados analiticamente com aqueles produzidos pelo solver.

A solução analítica é utilizada como **benchmark de validação** e não como mecanismo principal de geração dos tempos pelo ray tracing.

---

## Comparação entre ray tracing e NMO

Também foi desenvolvido um experimento para comparar os tempos produzidos pelo ray tracing com a aproximação convencional de NMO:

$$
t_{\mathrm{NMO}}^2(x)
=
t_0^2+
\frac{x^2}
{V_{\mathrm{RMS}}^2}.
$$

A velocidade RMS é dada por:

$$
V_{\mathrm{RMS}}
=
\sqrt{
\frac{
\sum_iV_i^2\Delta t_i
}{
\sum_i\Delta t_i
}
}.
$$

Os experimentos atuais apresentam concordância muito próxima para offsets menores e diferenças progressivamente maiores para offsets mais longos.

O experimento está disponível em:

```text
experiments/study_nmo_vs_ray.py
```

---

## Refletividade acústica

O gerador sintético atual utiliza a impedância acústica:

$$
Z=\rho V_P.
$$

Para duas camadas adjacentes, o coeficiente de reflexão em incidência normal é:

$$
R=
\frac{Z_2-Z_1}
{Z_2+Z_1}.
$$

Esses coeficientes fornecem uma representação simplificada das amplitudes das reflexões.

---

## Wavelet de Ricker

Os eventos sísmicos sintéticos são representados utilizando uma wavelet de Ricker:

$$
w(\tau)
=
\left(
1-2\pi^2f^2\tau^2
\right)
e^{-\pi^2f^2\tau^2},
$$

onde:

$$
\tau=t-t_r.
$$

Para um coeficiente de reflexão \(R\) e um tempo de chegada \(t_r\):

$$
A(t)=R\,w(t-t_r).
$$

Para múltiplos refletores:

$$
A(t)
=
\sum_i
R_iw(t-t_i).
$$

---

## Geração do CMP sintético

A biblioteca pode gerar um traço sísmico sintético para cada offset fonte-receptor de um gather CMP.

Para cada offset:

```text
EarthModel
     +
Par fonte-receptor
     |
     v
Traçamento de raios
     |
     v
Tempos de reflexão
     |
     v
Coeficientes de reflexão
     |
     v
Wavelets de Ricker
     |
     v
Traço sintético
```

Repetindo o processo para todos os offsets, obtemos:

$$
A(t,x),
$$

que representa um gather CMP sintético.

O experimento atual com três camadas apresenta duas interfaces internas refletoras e, consequentemente, dois eventos principais.

Um exemplo está disponível em:

```text
experiments/plot_synthetic_cmp.py
```

O gather pode ser visualizado tanto como imagem de amplitudes quanto como wiggle traces convencionais.

---

## Testes automatizados

O PySeisLab é desenvolvido utilizando testes automatizados com `pytest`.

Atualmente, os testes abrangem componentes como:

- materiais;
- geometrias;
- interfaces;
- camadas;
- `EarthModel`;
- fontes e receptores;
- aquisição CMP;
- geometria dos raios;
- pontos de reflexão;
- refração;
- traçamento de raios;
- tempos de trânsito;
- refletividade;
- wavelets de Ricker;
- traços sintéticos;
- geração de CMP sintético.

Estado atual:

```text
148 testes passando
```

Para executar todos os testes:

```bash
pytest
```

---

## Experimentos

O repositório possui o diretório `experiments/`, utilizado para experimentos numéricos, validações e visualizações.

Atualmente:

```text
experiments/
|-- plot_synthetic_cmp.py
`-- study_nmo_vs_ray.py
```

Esses scripts permanecem separados da biblioteca principal porque são utilizados para exploração científica, validação e visualização, e não como componentes centrais do pacote.

---

## Limitações atuais

O PySeisLab ainda está em desenvolvimento.

O fluxo sintético atual apresenta algumas limitações importantes:

- o fluxo completo está atualmente concentrado em meios isotrópicos horizontalmente estratificados;
- a modelagem sintética é baseada principalmente na cinemática dos raios;
- a equação completa da onda sísmica ainda não é resolvida;
- o fluxo atual está concentrado em reflexões P–P;
- ondas convertidas ainda não são modeladas de maneira geral;
- reflexões múltiplas ainda não estão incluídas de maneira geral;
- atenuação e absorção ainda não são completamente modeladas;
- o espalhamento geométrico ainda não é representado de maneira completa;
- uma modelagem AVO completa dependente do ângulo ainda não foi implementada;
- a refletividade atual utiliza uma aproximação acústica em incidência normal;
- `Vs` está representada no modelo de materiais, mas ainda não é plenamente utilizada no fluxo sintético P–P atual;
- a anisotropia VTI ainda não está integrada ao fluxo completo de geração CMP;
- ruído de aquisição e efeitos instrumentais realistas ainda não estão incluídos.

Portanto, a implementação atual deve ser interpretada como uma **estrutura de modelagem sísmica sintética baseada em raios e ainda em desenvolvimento**, e não como um simulador completo do campo de ondas.

---

## Roteiro de desenvolvimento

A estratégia atual consiste em concluir e validar primeiro todo o fluxo isotrópico de processamento antes da extensão para anisotropia VTI.

A sequência planejada é:

```text
CMP sintético
     |
     v
NMO isotrópico
     |
     v
Análise de semblance
     |
     v
Picking de velocidade
     |
     v
Correção NMO
     |
     v
Empilhamento
     |
     v
Extensão para VTI
```

Etapas posteriores deverão incluir modelagem de tempos anisotrópicos, análise de parâmetros VTI e estratégias de estimação de parâmetros.

---

## Direção da pesquisa

O PySeisLab pretende fornecer um ambiente controlado no qual o modelo geológico é conhecido e os dados sísmicos resultantes podem ser gerados e posteriormente processados dentro da mesma estrutura.

Isso permite realizar a seguinte comparação:

```text
Modelo geológico conhecido
          |
          v
Modelagem direta
          |
          v
CMP sintético
          |
          v
Processamento sísmico
          |
          v
Parâmetros estimados
          |
          v
Comparação com o modelo original
```

A implementação isotrópica constitui a referência inicial para a futura investigação de meios anisotrópicos VTI.

---

## Instalação para desenvolvimento

Clone o repositório:

```bash
git clone https://github.com/AmandaWayFerreira/PySeisLab.git
cd PySeisLab
```

Crie e ative um ambiente virtual e instale o pacote em modo editável:

```bash
pip install -e .
```

Execute os testes automatizados:

```bash
pytest
```

---

## Estágio de desenvolvimento

**PySeisLab é um projeto de pesquisa em desenvolvimento ativo.**

Marco atual:

```text
Modelo geológico isotrópico
          +
Aquisição CMP
          +
Traçamento de raios
          +
Validação dos tempos de trânsito
          +
Refletividade acústica
          +
Wavelets de Ricker
          +
Geração de CMP sintético
          =
Base funcional de modelagem isotrópica
```

A próxima etapa de implementação será o desenvolvimento do fluxo de processamento sísmico isotrópico, começando por **NMO e análise de semblance**, antes da extensão da estrutura para **meios VTI**.