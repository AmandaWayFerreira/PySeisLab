# PySeisLab

**PySeisLab** is a Python library under development for geological modeling, seismic ray tracing, and synthetic seismic data generation.

The project is being developed as a modular framework for studying seismic modeling and processing workflows, starting with isotropic layered media and later extending to anisotropic VTI media.

The current implementation connects geological models, CMP acquisition geometry, ray-based travel-time calculation, acoustic reflectivity, Ricker wavelets, and synthetic CMP generation.

---

## Current Status

The current development stage focuses on **isotropic horizontally layered media**.

The library currently supports:

- Geological models composed of layers and interfaces;
- physical properties including P-wave velocity (`Vp`), S-wave velocity (`Vs`), and density (`rho`);
- source and receiver geometry;
- CMP acquisition geometry;
- source-receiver offsets and common midpoints;
- isotropic ray tracing in horizontally layered media;
- numerical determination of the ray parameter;
- travel-time calculation;
- analytical validation of selected cases;
- comparison between ray-tracing travel times and NMO approximation;
- acoustic reflection coefficients;
- Ricker wavelet generation;
- synthetic seismic traces;
- synthetic CMP gathers;
- amplitude-image and wiggle-trace visualization;
- automated testing with `pytest`.

At the current development milestone:

```text
148 tests passed
```

---

## General Workflow

The current synthetic modeling workflow can be represented as:

```text
Geological Model
      |
      v
CMP Acquisition
      |
      v
Ray Tracing
      |
      v
Travel Times
      |
      v
Acoustic Reflectivity
      |
      v
Ricker Wavelet
      |
      v
Synthetic Traces
      |
      v
Synthetic CMP Gather
```

In mathematical form:

$$
\text{EarthModel} + \text{CMP}
\rightarrow
t_i(x)
\rightarrow
R_i
\rightarrow
A(t,x)
$$

---

## Project Architecture

PySeisLab follows a modular architecture.

```text
pyseislab/
|
|-- elastic/
|   `-- material properties
|
|-- geology/
|   |-- geometries
|   |-- interfaces
|   |-- layers
|   `-- EarthModel
|
|-- acquisition/
|   |-- sources
|   |-- receivers
|   |-- source-receiver pairs
|   `-- CMP acquisition
|
|-- raytracing/
|   `-- isotropic ray-tracing algorithms
|
|-- synthetic/
|   |-- travel-time modeling
|   |-- reflectivity
|   |-- Ricker wavelets
|   |-- synthetic traces
|   `-- synthetic CMP gathers
|
`-- processing/
    `-- seismic processing algorithms
```

This organization allows individual components to be developed and tested independently.

---

## Geological Model

A geological model is constructed from interfaces, layers, and material properties.

Each material can contain:

- P-wave velocity, \(V_P\);
- S-wave velocity, \(V_S\);
- density, \(\rho\).

For example, the current three-layer synthetic experiment uses:

| Layer | Thickness | Vp (m/s) | Vs (m/s) | Density (kg/m³) |
|---|---:|---:|---:|---:|
| 1 | 500 m | 2000 | 1000 | 2200 |
| 2 | 500 m | 2500 | 1250 | 2300 |
| 3 | 500 m | 3000 | 1500 | 2400 |

Layer thickness is determined from the depth difference between its upper and lower interfaces:

$$
h_i = z_{\mathrm{bottom}} - z_{\mathrm{top}}
$$

The current complete synthetic workflow primarily uses \(V_P\) for P-wave kinematics and \(V_P\) together with density for acoustic impedance.

---

## CMP Acquisition

PySeisLab contains objects representing seismic sources, receivers, source-receiver pairs, and CMP gathers.

For a common midpoint \(m\) and source-receiver offset \(x\), source and receiver coordinates are calculated as:

$$
x_S = m - \frac{x}{2}
$$

and

$$
x_R = m + \frac{x}{2}.
$$

The current example uses:

```text
CMP midpoint = 1500 m
Offsets      = 0 to 2000 m
Spacing      = 50 m
Number       = 41 traces
```

All source-receiver pairs therefore share the same midpoint while having different offsets.

---

## Isotropic Ray Tracing

One of the central components currently implemented in PySeisLab is the ray-tracing solver for isotropic horizontally layered media.

### Ray parameter

For a ray traveling through isotropic layers, Snell's law can be written using the ray parameter \(p\):

$$
p = \frac{\sin\theta_i}{V_i}
$$

which is conserved along the ray:

$$
\frac{\sin\theta_1}{V_1}
=
\frac{\sin\theta_2}{V_2}
=
\cdots
=
p.
$$

The propagation angle in each layer is therefore:

$$
\theta_i = \arcsin(pV_i).
$$

---

## Horizontal Ray Displacement

For a layer of thickness \(h_i\), the horizontal displacement of one ray segment is:

$$
\Delta x_i = h_i \tan\theta_i.
$$

For a reflected ray in horizontally layered media, including downward and upward propagation:

$$
x(p)
=
2\sum_i h_i\tan\theta_i.
$$

Using the ray parameter:

$$
\tan\theta_i
=
\frac{pV_i}
{\sqrt{1-(pV_i)^2}},
$$

which gives:

$$
x(p)
=
2\sum_i
\frac{h_i pV_i}
{\sqrt{1-(pV_i)^2}}.
$$

---

## Numerical Determination of the Ray Parameter

The user specifies the desired source-receiver offset.

The ray-tracing solver determines the ray parameter \(p\) that satisfies:

$$
x(p)-x_{\mathrm{target}}=0.
$$

The current implementation uses a numerical **bisection search** to determine the appropriate ray parameter.

The conceptual workflow is:

```text
Target offset
     |
     v
Candidate ray parameter p
     |
     v
Angles in each layer
     |
     v
Calculated offset x(p)
     |
     v
Compare with target offset
     |
     v
Update p
     |
     v
Converged ray parameter
```

---

## Travel-Time Calculation

Once the ray parameter is determined, the travel time through each layer can be calculated.

For one ray segment:

$$
\Delta t_i
=
\frac{h_i}
{V_i\cos\theta_i}.
$$

For downward and upward propagation:

$$
t(p)
=
2\sum_i
\frac{h_i}
{V_i\cos\theta_i}.
$$

Since

$$
\cos\theta_i
=
\sqrt{1-(pV_i)^2},
$$

the travel time can be written as:

$$
t(p)
=
2\sum_i
\frac{h_i}
{V_i\sqrt{1-(pV_i)^2}}.
$$

Therefore, the main ray-tracing sequence is:

$$
x_{\mathrm{target}}
\rightarrow
p
\rightarrow
\theta_i
\rightarrow
x_i
\rightarrow
t.
$$

---

## Ray-Tracing Validation

The numerical solver is tested against known analytical solutions whenever possible.

For a homogeneous isotropic medium with a horizontal reflector, the analytical reflection travel time is:

$$
t(x)
=
\frac{2}{V}
\sqrt{
h^2+
\left(\frac{x}{2}\right)^2
}.
$$

This provides a controlled benchmark for comparing analytical and numerical travel times.

The analytical solution is used for **validation** and is not the mechanism used by the ray-tracing solver to generate its results.

---

## Ray Tracing and NMO Comparison

An additional experiment compares ray-tracing travel times with the conventional NMO approximation:

$$
t_{\mathrm{NMO}}^2(x)
=
t_0^2+
\frac{x^2}
{V_{\mathrm{RMS}}^2}.
$$

The RMS velocity is given by:

$$
V_{\mathrm{RMS}}
=
\sqrt{
\frac{
\sum_i V_i^2\Delta t_i
}{
\sum_i\Delta t_i
}
}.
$$

The current experiments show very close agreement at smaller offsets, with increasing differences at larger offsets.

This comparison is available in:

```text
experiments/study_nmo_vs_ray.py
```

---

## Acoustic Reflectivity

The current synthetic generator uses acoustic impedance:

$$
Z = \rho V_P.
$$

For two adjacent layers, the normal-incidence reflection coefficient is:

$$
R
=
\frac{Z_2-Z_1}
{Z_2+Z_1}.
$$

These coefficients provide a simplified representation of reflection amplitudes.

---

## Ricker Wavelet

Synthetic seismic events are represented using a Ricker wavelet.

The wavelet is defined as:

$$
w(\tau)
=
\left(
1-2\pi^2f^2\tau^2
\right)
e^{-\pi^2f^2\tau^2},
$$

where:

$$
\tau=t-t_r.
$$

For a reflection coefficient \(R\) and arrival time \(t_r\):

$$
A(t)=R\,w(t-t_r).
$$

For multiple reflectors:

$$
A(t)
=
\sum_i
R_iw(t-t_i).
$$

---

## Synthetic CMP Generation

The library can generate a synthetic trace for each source-receiver offset in a CMP gather.

For each offset:

```text
EarthModel
    +
Source-Receiver Pair
    |
    v
Ray Tracing
    |
    v
Reflection Travel Times
    |
    v
Reflection Coefficients
    |
    v
Ricker Wavelets
    |
    v
Synthetic Trace
```

Repeating this process for all offsets produces:

$$
A(t,x),
$$

a synthetic CMP gather.

The current three-layer experiment contains two internal reflection events.

An example is available in:

```text
experiments/plot_synthetic_cmp.py
```

The gather can be visualized both as an amplitude image and as conventional wiggle traces.

---

## Automated Tests

PySeisLab is developed using automated tests with `pytest`.

The tests currently cover components including:

- materials;
- geometries;
- interfaces;
- layers;
- EarthModel;
- sources and receivers;
- CMP acquisition;
- ray geometry;
- reflection points;
- refraction;
- ray tracing;
- travel times;
- reflectivity;
- Ricker wavelets;
- synthetic traces;
- synthetic CMP generation.

Current status:

```text
148 passed
```

To run the test suite:

```bash
pytest
```

---

## Experiments

The repository includes an `experiments/` directory for numerical experiments and visualization scripts.

Currently:

```text
experiments/
|-- plot_synthetic_cmp.py
`-- study_nmo_vs_ray.py
```

These scripts are kept separate from the main library because they are used for scientific exploration, validation, and visualization rather than core package functionality.

---

## Current Limitations

PySeisLab is still under active development.

The current synthetic workflow has several important limitations:

- the complete workflow currently focuses on isotropic horizontally layered media;
- synthetic modeling is primarily based on ray kinematics;
- the full seismic wave equation is not solved;
- the current workflow focuses on P-P reflections;
- converted waves are not yet modeled in the complete workflow;
- multiple reflections are not yet generally included;
- attenuation and absorption are not yet fully modeled;
- geometrical spreading is not yet fully represented;
- full angle-dependent AVO modeling is not yet implemented;
- current reflectivity uses a normal-incidence acoustic approximation;
- `Vs` is represented in the material model but is not yet fully used in the current P-P synthetic workflow;
- VTI anisotropy is not yet integrated into the complete synthetic CMP workflow;
- realistic acquisition noise and instrumental effects are not yet included.

Therefore, the current implementation should be interpreted as a **ray-based synthetic seismic modeling framework under development**, rather than a complete wavefield simulator.

---

## Development Roadmap

The current development strategy is to complete and validate the isotropic processing workflow before extending the library to VTI anisotropy.

The planned sequence is:

```text
Synthetic CMP
     |
     v
Isotropic NMO
     |
     v
Semblance Analysis
     |
     v
Velocity Picking
     |
     v
NMO Correction
     |
     v
Stack
     |
     v
VTI Extension
```

Future stages are expected to include anisotropic travel-time modeling, VTI parameter analysis, and parameter-estimation strategies.

---

## Research Direction

PySeisLab is intended to provide a controlled environment in which the geological model is known and the resulting seismic data can be generated and processed within the same framework.

This allows comparisons between:

```text
Known Earth Model
        |
        v
Forward Modeling
        |
        v
Synthetic CMP
        |
        v
Seismic Processing
        |
        v
Estimated Parameters
        |
        v
Comparison with the Original Model
```

The isotropic implementation provides the reference framework for future investigation of anisotropic VTI media.

---

## Installation for Development

Clone the repository:

```bash
git clone https://github.com/AmandaWayFerreira/PySeisLab.git
cd PySeisLab
```

Create and activate a virtual environment, then install the package in editable mode:

```bash
pip install -e .
```

Run the automated tests:

```bash
pytest
```

---

## Development Stage

**PySeisLab is a research-oriented project under active development.**

Current milestone:

```text
Isotropic geological model
        +
CMP acquisition
        +
Ray tracing
        +
Travel-time validation
        +
Acoustic reflectivity
        +
Ricker wavelets
        +
Synthetic CMP generation
        =
Functional isotropic modeling baseline
```

The next implementation stage is the development of the isotropic seismic processing workflow, beginning with **NMO and semblance analysis**, before extending the framework to **VTI media**.