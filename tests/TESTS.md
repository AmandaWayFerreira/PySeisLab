# PySeisLab — Testes Automatizados

## Marco 1 — Estrutura geológica básica

Status: **36 testes passando**

Esta primeira bateria de testes valida a infraestrutura básica utilizada
para a construção dos modelos geológicos do PySeisLab.

### Material

Testes relacionados à classe `Material`:

- criação de material isotrópico;
- validação de Vp;
- validação de Vs;
- condição Vp > Vs;
- validação da densidade;
- cálculo do módulo de cisalhamento (mu);
- cálculo do primeiro parâmetro de Lamé (lambda);
- cálculo do módulo de compressibilidade.

### Geometry

Testes relacionados às geometrias:

- `HorizontalGeometry`;
- profundidade constante;
- rejeição de profundidade negativa;
- `InclinedGeometry`;
- inclinações positivas e negativas.

### Interface

Testes relacionados às interfaces geológicas:

- criação de interface;
- domínio horizontal;
- cálculo de z(x);
- rejeição de domínio inválido;
- rejeição de consultas fora do domínio;
- interfaces horizontais e inclinadas.

### Layer

Testes relacionados às camadas:

- criação de camada;
- cálculo de espessura;
- espessura variável lateralmente;
- domínio horizontal comum;
- rejeição de interfaces sem domínio comum;
- rejeição de espessura negativa;
- detecção de cruzamento de interfaces;
- método `contains(x, z)`;
- convenção de fronteira:

  z_top <= z < z_bottom

### EarthModel

Testes relacionados ao modelo geológico:

- criação do modelo;
- rejeição de modelo vazio;
- compartilhamento de interfaces entre camadas;
- domínio horizontal global;
- rejeição de modelo sem domínio horizontal comum;
- localização de camada com `find_layer(x, z)`;
- tratamento de pontos fora do modelo;
- convenção de pontos sobre interfaces;
- consulta de material com `material_at(x, z)`.

## Resultado

A infraestrutura básica:

Material -> Geometry -> Interface -> Layer -> EarthModel

está protegida por uma primeira bateria de testes automatizados.

Resultado registrado:

**36 testes passando**

## Próxima etapa

Desenvolvimento do módulo de aquisição sísmica (`acquisition`):

- fontes;
- receptores;
- geometria de aquisição;
- offsets;
- preparação para modelagem sísmica direta.

---

## Marco 2 — Geometria de aquisição sísmica CMP

Status: **64 testes passando**

O Marco 2 introduz a infraestrutura básica para representação e geração
automática de geometrias de aquisição sísmica CMP no PySeisLab.

### Source

Implementação da classe `Source` para representar uma fonte sísmica no
plano x-z.

Testes realizados:

- criação de fonte;
- armazenamento das coordenadas x e z;
- rejeição de profundidade negativa;
- permissão de coordenadas horizontais negativas.

### Receiver

Implementação da classe `Receiver` para representar um receptor sísmico
no plano x-z.

Testes realizados:

- criação de receptor;
- armazenamento das coordenadas x e z;
- rejeição de profundidade negativa;
- permissão de coordenadas horizontais negativas.

### SourceReceiverPair

Implementação da classe `SourceReceiverPair`, responsável por associar
uma fonte a um receptor.

Foram implementados:

- associação entre Source e Receiver;
- cálculo do offset;
- cálculo do midpoint.

Convenção adotada:

offset = xr - xs

O offset é armazenado como valor completo e assinado.

O midpoint é calculado por:

midpoint = (xs + xr) / 2

Offsets positivos, negativos e nulos são permitidos.

### CMPGather

Implementação da classe `CMPGather`, responsável por reunir pares
fonte-receptor pertencentes ao mesmo common midpoint.

Foram implementados:

- armazenamento dos pares fonte-receptor;
- determinação do midpoint comum;
- rejeição de gather vazio;
- rejeição de pares com midpoints diferentes;
- obtenção da lista de offsets;
- ordenação dos pares pelo módulo do offset.

Todos os pares pertencentes a um mesmo `CMPGather` devem possuir o
mesmo midpoint.

### CMPAcquisition

Implementação da classe `CMPAcquisition` para geração automática de uma
geometria CMP a partir de um midpoint e uma lista de offsets.

Para cada offset, as posições da fonte e do receptor são calculadas por:

xs = midpoint - offset / 2

xr = midpoint + offset / 2

Foram implementados:

- armazenamento do midpoint;
- armazenamento dos offsets;
- geração automática de Source;
- geração automática de Receiver;
- geração de SourceReceiverPair;
- geração de todos os pares da aquisição;
- geração automática de CMPGather;
- suporte a offset positivo;
- suporte a offset zero;
- suporte a offset negativo;
- suporte a midpoint negativo;
- rejeição de lista vazia de offsets;
- rejeição de offsets não numéricos;
- rejeição de midpoint não numérico.

### Fluxo implementado

CMPAcquisition
    |
    +-- midpoint
    +-- offsets
    |
    v
Source + Receiver
    |
    v
SourceReceiverPair
    |
    +-- offset
    +-- midpoint
    |
    v
CMPGather

### Convenção importante

No módulo de aquisição:

offset = xr - xs

representa o offset fonte-receptor completo e assinado.

Na futura implementação das equações de tempo de trânsito, NMO e VTI,
a convenção utilizada em cada formulação deverá ser explicitamente
verificada, pois algumas formulações da literatura utilizam h como
half-offset.

## Resultado do Marco 2

A infraestrutura básica de aquisição CMP está implementada e integrada
à bateria de testes automatizados do PySeisLab.

Resultado registrado:

**64 testes passando**

## Próximas etapas

- registrar o Marco 2 no Git;
- integrar o projeto a um repositório privado no GitHub;
- iniciar a integração entre `EarthModel` e a geometria de aquisição;
- desenvolver a modelagem sísmica direta;
- calcular tempos de trânsito;
- gerar traços sísmicos sintéticos;
- construir sismogramas CMP;
- posteriormente implementar NMO, semblance e extensão para meios VTI.  