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