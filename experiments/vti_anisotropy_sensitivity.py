
import numpy as np

from pyseislab.elastic.vti_material import VTIMaterial

from pyseislab.raytracing.vti_layered import (
    mixed_reflection_traveltime_curve,
)


# ==========================================
# 1. Propriedades fixas do modelo
# ==========================================

h1 = 500.0
v1 = 2000.0

h2 = 500.0
vp0 = 2500.0
vs0 = 1250.0
rho = 2300.0

r = (vs0 / vp0)**2

t01 = 2.0 * h1 / v1
t02 = 2.0 * h2 / vp0

t0 = t01 + t02


# ==========================================
# 2. Modelos anisotropicos
# ==========================================

models = {
    "M1": (0.00, 0.00),
    "M2": (0.05, 0.02),
    "M3": (0.10, 0.05),
    "M4": (0.15, 0.08),
    "M5": (0.20, 0.10),
}

offsets = np.arange(
    0.0,
    2000.0 + 25.0,
    25.0,
)

results = {}


# ==========================================
# 3. Experimento de sensibilidade
# ==========================================

for name, (epsilon, delta) in models.items():

    material = VTIMaterial(
        vp0=vp0,
        vs0=vs0,
        rho=rho,
        epsilon=epsilon,
        delta=delta,
    )

    # --------------------------------------
    # 3.1 Tempos pelo solver de raios
    # --------------------------------------

    t_ray = np.asarray(
        mixed_reflection_traveltime_curve(
            offsets=offsets,
            iso_thickness=h1,
            iso_velocity=v1,
            vti_thickness=h2,
            vti_material=material,
        )
    )

    # --------------------------------------
    # 3.2 Parametros efetivos
    # --------------------------------------

    vnmo1 = v1

    vnmo2 = vp0 * np.sqrt(
        1.0 + 2.0 * delta
    )

    vnmo_eff = np.sqrt(
        (
            t01 * vnmo1**2
            + t02 * vnmo2**2
        ) / t0
    )

    eta1 = 0.0

    eta2 = (
        (epsilon - delta)
        / (1.0 + 2.0 * delta)
    )

    eta_eff = (
        (
            t01 * vnmo1**4 * (1.0 + 8.0 * eta1)
            + t02 * vnmo2**4 * (1.0 + 8.0 * eta2)
        )
        / (t0 * vnmo_eff**4)
        - 1.0
    ) / 8.0

    # --------------------------------------
    # 3.3 Coeficientes de quarta ordem
    # --------------------------------------

    B = (
        epsilon
        - (4.0 / 3.0) * delta
        - 0.5 * delta**2
        + (
            2.0 * delta * (epsilon - delta)
            / (1.0 - r)
        )
    )

    C3 = (
        4.0 * B
        + 4.0 * delta**2
        + (10.0 / 3.0) * delta
        + 0.5
    )

    a1 = 2.0 * (
        h1 * v1
        + h2 * vp0 * (1.0 + 2.0 * delta)
    )

    a3 = (
        h1 * v1**3
        + 2.0 * h2 * vp0**3 * C3
    )

    A2 = t0 / a1

    A4 = (
        1.0 / (4.0 * a1**2)
        - t0 * a3 / (2.0 * a1**4)
    )

    # --------------------------------------
    # 3.4 Aproximacao hiperbolica
    # --------------------------------------

    t_hyperbolic = np.sqrt(
        t0**2
        + offsets**2 / vnmo_eff**2
    )

    # --------------------------------------
    # 3.5 Expansao de quarta ordem
    # --------------------------------------

    t_fourth_squared = (
        t0**2
        + A2 * offsets**2
        + A4 * offsets**4
    )

    if np.any(t_fourth_squared <= 0.0):
        raise ValueError(
            f"Tempo ao quadrado invalido em {name}"
        )

    t_fourth = np.sqrt(t_fourth_squared)

    # --------------------------------------
    # 3.6 Alkhalifah-Tsvankin
    # --------------------------------------

    t_at = np.sqrt(
        t0**2
        + offsets**2 / vnmo_eff**2
        - (
            2.0 * eta_eff * offsets**4
            / (
                vnmo_eff**2
                * (
                    t0**2 * vnmo_eff**2
                    + (1.0 + 2.0 * eta_eff)
                    * offsets**2
                )
            )
        )
    )

    # --------------------------------------
    # 3.7 Verificacao dos tempos
    # --------------------------------------

    for curve in [
        t_ray,
        t_hyperbolic,
        t_fourth,
        t_at,
    ]:

        if not np.all(np.isfinite(curve)):
            raise ValueError(
                f"Tempos nao finitos em {name}"
            )

        if not np.isclose(
            curve[0],
            t0,
            atol=1e-9,
            rtol=0.0,
        ):
            raise ValueError(
                f"Tempo vertical incorreto em {name}"
            )

    # --------------------------------------
    # 3.8 Erros em milissegundos
    # --------------------------------------

    error_hyperbolic = 1000.0 * (
        t_hyperbolic - t_ray
    )

    error_fourth = 1000.0 * (
        t_fourth - t_ray
    )

    error_at = 1000.0 * (
        t_at - t_ray
    )

    # --------------------------------------
    # 3.9 Armazenamento dos resultados
    # --------------------------------------

    results[name] = {
        "epsilon": epsilon,
        "delta": delta,
        "eta": eta2,
        "eta_eff": eta_eff,
        "vnmo_eff": vnmo_eff,
        "A2": A2,
        "A4": A4,
        "offsets": offsets.copy(),
        "t_ray": t_ray,
        "t_hyperbolic": t_hyperbolic,
        "t_fourth": t_fourth,
        "t_at": t_at,
        "error_hyperbolic": error_hyperbolic,
        "error_fourth": error_fourth,
        "error_at": error_at,
    }

    # --------------------------------------
    # 3.10 Resumo numerico
    # --------------------------------------

    print(f"\nMODELO {name}")
    print("=" * 50)

    print(f"Epsilon = {epsilon:.4f}")
    print(f"Delta = {delta:.4f}")
    print(f"Eta da camada = {eta2:.8f}")
    print(f"Eta efetivo = {eta_eff:.8f}")

    print(f"t0 = {t0:.6f} s")
    print(f"Vnmo efetiva = {vnmo_eff:.6f} m/s")

    print(f"A2 = {A2:.10e}")
    print(f"A4 = {A4:.10e}")

    approximations = [
        (
            "Hiperbolica",
            t_hyperbolic,
            error_hyperbolic,
        ),
        (
            "Quarta ordem",
            t_fourth,
            error_fourth,
        ),
        (
            "Alkhalifah-Tsvankin",
            t_at,
            error_at,
        ),
    ]

    for method, t_approx, error in approximations:

        index = np.argmax(np.abs(error))

        max_error = np.max(np.abs(error))

        rmse = np.sqrt(
            np.mean(error**2)
        )

        relative_error = 100.0 * np.max(
            np.abs(t_approx - t_ray) / t_ray
        )

        print(f"\n{method}")
        print("-" * 35)

        print(
            f"Erro maximo absoluto = "
            f"{max_error:.6f} ms"
        )

        print(
            f"Offset do erro maximo = "
            f"{offsets[index]:.0f} m"
        )

        print(f"RMSE = {rmse:.6f} ms")

        print(
            f"Erro em 2000 m = "
            f"{error[-1]:+.6f} ms"
        )

        print(
            f"Erro relativo maximo = "
            f"{relative_error:.8f} %"
        )


print("\nExperimento finalizado.")



# ==========================================
# 4. Graficos comparativos
# ==========================================

import matplotlib.pyplot as plt
from pathlib import Path

output_dir = Path("experiments/results/sensitivity")
output_dir.mkdir(parents=True, exist_ok=True)

# ------------------------------------------
# 4.1 Tempos pelo solver de raios
# ------------------------------------------

plt.figure(figsize=(10, 6))

for name, data in results.items():

    plt.plot(
        data["offsets"],
        data["t_ray"],
        linewidth=2,
        label=(
            f"{name}: "
            f"eps={data['epsilon']:.2f}, "
            f"delta={data['delta']:.2f}"
        ),
    )

plt.xlabel("Offset (m)")
plt.ylabel("Reflection traveltime (s)")
plt.title("PySeisLab - Anisotropy sensitivity")
plt.grid(alpha=0.3)
plt.legend()
plt.tight_layout()

plt.savefig(
    output_dir / "ray_traveltimes.png",
    dpi=300,
)


# ------------------------------------------
# 4.2 Erros individuais por modelo
# ------------------------------------------

fig, axes = plt.subplots(
    2, 3,
    figsize=(16, 9),
    sharex=True,
    sharey=True,
)

axes = axes.ravel()

for ax, (name, data) in zip(
    axes,
    results.items(),
):

    ax.axhline(
        0.0,
        color="black",
        linewidth=0.8,
    )

    ax.plot(
        data["offsets"],
        data["error_hyperbolic"],
        label="Hyperbolic",
    )

    ax.plot(
        data["offsets"],
        data["error_fourth"],
        label="Fourth order",
    )

    ax.plot(
        data["offsets"],
        data["error_at"],
        label="Alkhalifah-Tsvankin",
    )

    ax.set_title(
        f"{name} - "
        f"eps={data['epsilon']:.2f}, "
        f"delta={data['delta']:.2f}"
    )

    ax.set_xlabel("Offset (m)")
    ax.set_ylabel("Traveltime error (ms)")
    ax.grid(alpha=0.3)
    ax.legend(fontsize=8)

axes[-1].axis("off")

fig.suptitle(
    "Traveltime approximation errors",
    fontsize=16,
)

fig.tight_layout()

fig.savefig(
    output_dir / "errors_by_model.png",
    dpi=300,
)


# ------------------------------------------
# 4.3 Erro maximo versus eta efetivo
# ------------------------------------------

eta_values = np.array([
    data["eta_eff"]
    for data in results.values()
])

methods = {
    "Hyperbolic": "error_hyperbolic",
    "Fourth order": "error_fourth",
    "Alkhalifah-Tsvankin": "error_at",
}

plt.figure(figsize=(10, 6))

for label, key in methods.items():

    max_errors = [
        np.max(np.abs(data[key]))
        for data in results.values()
    ]

    plt.plot(
        eta_values,
        max_errors,
        marker="o",
        linewidth=2,
        label=label,
    )

plt.xlabel("Effective eta")
plt.ylabel("Maximum absolute error (ms)")
plt.title("Maximum error versus effective eta")
plt.grid(alpha=0.3)
plt.legend()
plt.tight_layout()

plt.savefig(
    output_dir / "maximum_error_vs_eta.png",
    dpi=300,
)


# ------------------------------------------
# 4.4 RMSE versus eta efetivo
# ------------------------------------------

plt.figure(figsize=(10, 6))

for label, key in methods.items():

    rmse_values = [
        np.sqrt(np.mean(data[key]**2))
        for data in results.values()
    ]

    plt.plot(
        eta_values,
        rmse_values,
        marker="o",
        linewidth=2,
        label=label,
    )

plt.xlabel("Effective eta")
plt.ylabel("RMSE (ms)")
plt.title("RMSE versus effective eta")
plt.grid(alpha=0.3)
plt.legend()
plt.tight_layout()

plt.savefig(
    output_dir / "rmse_vs_eta.png",
    dpi=300,
)

print("\nGraficos salvos em:")
print(output_dir.resolve())

plt.show()
