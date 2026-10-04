import math

from pyseislab.elastic.vti_material import (
    VTIMaterial,
)

from pyseislab.elastic.christoffel import (
    phase_velocities_xz,
)

from pyseislab.elastic.group_velocity import (
    qp_group_velocity_xz,
    qp_group_angle,
)


# ==================================================
# MATERIAL VTI
# ==================================================

material = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.15,
    delta=0.08,
)


# ==================================================
# ÂNGULOS DE FASE
# ==================================================

angles_deg = [
    0.0,
    15.0,
    30.0,
    45.0,
    60.0,
    75.0,
    90.0,
]


print()
print("FASE x GRUPO - qP VTI")
print("-" * 74)

print(
    "theta (°) | "
    "Vfase (m/s) | "
    "Vgrupo (m/s) | "
    "psi (°) | "
    "psi-theta (°)"
)

print("-" * 74)


for angle_deg in angles_deg:

    theta = math.radians(
        angle_deg
    )

    v_phase, _ = phase_velocities_xz(
        material=material,
        theta=theta,
    )

    vgx, vgz = qp_group_velocity_xz(
        material=material,
        theta=theta,
    )

    v_group = math.sqrt(
        vgx ** 2
        + vgz ** 2
    )

    psi = qp_group_angle(
        material=material,
        theta=theta,
    )

    psi_deg = math.degrees(
        psi
    )

    difference = (
        psi_deg - angle_deg
    )

    print(
        f"{angle_deg:9.1f} | "
        f"{v_phase:12.2f} | "
        f"{v_group:12.2f} | "
        f"{psi_deg:7.2f} | "
        f"{difference:13.2f}"
    )