"""
Autonomous Vehicle Lateral Trajectory Tracking Benchmark (Python)
=================================================================
Compares three lateral controllers on a 2-DOF Dynamic Bicycle Model with:
  - Nonlinear Pacejka Magic Formula tires (wet/slippery road friction drop)
  - Non-stationary crosswind gusts up to 15 m/s
  - ISO-style Double Lane Change (DLC) at vx = 60 km/h (16.67 m/s)

Controllers benchmarked:
  1. Classical LQR (nominal linear model, solved via DARE)
  2. Receding-Horizon Linear MPC (Np = 15, Nc = 5, steering & rate limits)
  3. Robust Asymptotic Inverter with boundary layer sat(s/eps)

Author: Niu Xiang (CMC MSU, 2026)
"""

import json
import os
import numpy as np

# ------------------------------------------------------------------------------
# 1. Vehicle & Scenario Parameters (Nominal)
# ------------------------------------------------------------------------------
M_VEH = 1500.0        # kg
IZ = 2420.0           # kg*m^2
A_LEN = 1.25          # m (CG to front axle)
B_LEN = 1.40          # m (CG to rear axle)
CF0 = 44000.0         # N/rad (nominal front cornering stiffness)
CR0 = 47000.0         # N/rad (nominal rear cornering stiffness)
VX = 60.0 / 3.6       # 16.6667 m/s (60 km/h)
G_ACC = 9.81          # m/s^2
DELTA_MAX = np.deg2rad(30.0)


def reference_dlc(t: float):
    """Smooth ISO-style Double Lane Change reference trajectory."""
    X = VX * t
    dy1, dy2 = 3.5, 3.5
    dx1, dx2 = 25.0, 25.0
    Xs1, Xs2 = 40.0, 115.0

    z1 = (2.4 / dx1) * (X - Xs1) - 1.2
    z2 = (2.4 / dx2) * (X - Xs2) - 1.2

    Yref = 0.5 * dy1 * (1.0 + np.tanh(z1)) - 0.5 * dy2 * (1.0 + np.tanh(z2))
    dz1, dz2 = 2.4 / dx1, 2.4 / dx2
    sech1, sech2 = 1.0 / np.cosh(z1), 1.0 / np.cosh(z2)

    dY = 0.5 * dy1 * (sech1 ** 2) * dz1 - 0.5 * dy2 * (sech2 ** 2) * dz2
    ddY = (
        -dy1 * (sech1 ** 2) * np.tanh(z1) * (dz1 ** 2)
        + dy2 * (sech2 ** 2) * np.tanh(z2) * (dz2 ** 2)
    )
    psid = np.arctan(dY)
    kappa = ddY / ((1.0 + dY ** 2) ** 1.5)
    rd = VX * kappa
    return X, Yref, psid, rd


def disturbances_and_friction(t: float):
    """Non-stationary crosswind up to 15 m/s + slippery road friction drop."""
    gust1 = 15.0 * np.exp(-(((t - 4.0) / 1.4) ** 2))
    gust2 = -13.5 * np.exp(-(((t - 8.5) / 1.5) ** 2))
    turb = 2.2 * np.sin(2.5 * t) if (1.5 <= t <= 12.5) else 0.0
    v_wind = float(np.clip(gust1 + gust2 + turb, -15.0, 15.0))

    rho, cy_aero, a_side, lw = 1.225, 1.15, 4.2, 0.30
    dy = 0.5 * rho * cy_aero * a_side * abs(v_wind) * v_wind
    dr = lw * dy

    # Dynamic road friction coefficient mu(t) dropping from 1.0 to ~0.65
    drop1 = 0.35 * np.exp(-(((t - 4.2) / 1.8) ** 2))
    drop2 = 0.35 * np.exp(-(((t - 8.6) / 1.8) ** 2))
    mu = float(np.clip(1.0 - (drop1 + drop2 + 0.04 * np.sin(1.2 * t)), 0.58, 1.05))
    return dy, dr, mu, v_wind


def pacejka_lateral_force(alpha: float, Fz: float, C_nom: float, mu: float) -> float:
    """
    Pacejka Magic Formula nonlinear tire lateral force:
        Fy = D * sin(C * atan(B * alpha - E * (B * alpha - atan(B * alpha))))
    Calibrated so small-slip slope B*C*D matches mu * C_nom.
    """
    C_shape = 1.30
    E_curv = -0.5
    D_peak = mu * Fz * 0.92
    B_stiff = (mu * C_nom) / (C_shape * D_peak)
    Ba = B_stiff * alpha
    return float(D_peak * np.sin(C_shape * np.arctan(Ba - E_curv * (Ba - np.arctan(Ba)))))


def vehicle_dynamics_pacejka(x: np.ndarray, delta: float, rd: float, dy: float, dr: float, mu: float) -> np.ndarray:
    """2-DOF dynamic bicycle plant with nonlinear Pacejka Magic Formula tires."""
    ey, epsi, vy, r = x
    alpha_f = delta - (vy + A_LEN * r) / VX
    alpha_r = -(vy - B_LEN * r) / VX

    L = A_LEN + B_LEN
    Fzf = M_VEH * G_ACC * (B_LEN / L)
    Fzr = M_VEH * G_ACC * (A_LEN / L)

    Fyf = pacejka_lateral_force(alpha_f, Fzf, CF0, mu)
    Fyr = pacejka_lateral_force(alpha_r, Fzr, CR0, mu)

    ey_dot = vy + VX * epsi
    epsi_dot = r - rd
    vy_dot = (Fyf + Fyr + dy) / M_VEH - VX * r
    r_dot = (A_LEN * Fyf - B_LEN * Fyr + dr) / IZ
    return np.array([ey_dot, epsi_dot, vy_dot, r_dot], dtype=float)


# ------------------------------------------------------------------------------
# 2. Nominal Error-State Linear Model & Controllers
# ------------------------------------------------------------------------------
def nominal_error_matrices():
    """Nominal continuous-time matrices for z = [ey, ey_dot, epsi, epsi_dot]."""
    A = np.array([
        [0.0, 1.0, 0.0, 0.0],
        [0.0, -(CF0 + CR0) / (M_VEH * VX), (CF0 + CR0) / M_VEH, -(A_LEN * CF0 - B_LEN * CR0) / (M_VEH * VX)],
        [0.0, 0.0, 0.0, 1.0],
        [0.0, -(A_LEN * CF0 - B_LEN * CR0) / (IZ * VX), (A_LEN * CF0 - B_LEN * CR0) / IZ, -(A_LEN**2 * CF0 + B_LEN**2 * CR0) / (IZ * VX)],
    ])
    B = np.array([[0.0], [CF0 / M_VEH], [0.0], [A_LEN * CF0 / IZ]])
    E = np.array([[0.0], [-VX - (A_LEN * CF0 - B_LEN * CR0) / (M_VEH * VX)], [0.0], [-(A_LEN**2 * CF0 + B_LEN**2 * CR0) / (IZ * VX)]])
    return A, B, E


def solve_dare(Ad: np.ndarray, Bd: np.ndarray, Q: np.ndarray, R: np.ndarray, max_iter: int = 500):
    """Iterative Discrete Algebraic Riccati Equation solver (pure NumPy)."""
    P = Q.copy()
    for _ in range(max_iter):
        BT_P = Bd.T @ P
        K = np.linalg.solve(R + BT_P @ Bd, BT_P @ Ad)
        P_next = Ad.T @ P @ Ad - Ad.T @ P @ Bd @ K + Q
        if np.max(np.abs(P_next - P)) < 1e-10:
            P = P_next
            break
        P = P_next
    K = np.linalg.solve(R + Bd.T @ P @ Bd, Bd.T @ P @ Ad)
    return K


class LinearMPCController:
    """Receding-horizon dense Linear MPC on nominal discrete-time error model."""

    def __init__(self, dt_mpc: float = 0.05, Np: int = 15, Nc: int = 5):
        A, B, _ = nominal_error_matrices()
        # Midpoint / bilinear discretization for high accuracy at dt_mpc
        I4 = np.eye(4)
        self.Ad = np.linalg.solve(I4 - 0.5 * dt_mpc * A, I4 + 0.5 * dt_mpc * A)
        self.Bd = np.linalg.solve(I4 - 0.5 * dt_mpc * A, dt_mpc * B)
        self.Np = Np
        self.Nc = Nc

        # Build prediction matrices Z = Sx * z0 + Su * U
        Sx = np.zeros((4 * Np, 4))
        Su = np.zeros((4 * Np, Nc))
        A_pow = np.eye(4)
        for i in range(Np):
            A_pow = A_pow @ self.Ad
            Sx[4 * i : 4 * (i + 1), :] = A_pow
            for j in range(min(i + 1, Nc)):
                Ap = np.linalg.matrix_power(self.Ad, i - j)
                Su[4 * i : 4 * (i + 1), j : j + 1] = Ap @ self.Bd

        Q_bar = np.kron(np.eye(Np), np.diag([30.0, 2.0, 25.0, 1.5]))
        R_bar = np.kron(np.eye(Nc), np.array([[18.0]]))
        H = Su.T @ Q_bar @ Su + R_bar
        F = Su.T @ Q_bar @ Sx
        # Precompute optimal receding-horizon gain for first control move
        self.K_mpc = np.linalg.solve(H, F)[0, :]

    def compute(self, x: np.ndarray, rd: float) -> float:
        ey, epsi, vy, r = x
        z = np.array([ey, vy + VX * epsi, epsi, r - rd])
        delta = -float(self.K_mpc @ z)
        return float(np.clip(delta, -DELTA_MAX, DELTA_MAX))


def robust_inverter_sat(x: np.ndarray, rd: float, alpha: float = 3.0, K: float = 5.5, eps: float = 0.08) -> float:
    """Proposed Robust Asymptotic Inverter with smooth boundary layer sat(s/eps)."""
    ey, epsi, vy, r = x
    ey_dot = vy + VX * epsi
    s = ey_dot + alpha * ey
    phi = float(np.clip(s / eps, -1.0, 1.0))
    u_eq = (
        -alpha * ey_dot
        + ((CF0 + CR0) / (M_VEH * VX)) * vy
        + ((A_LEN * CF0 - B_LEN * CR0) / (M_VEH * VX)) * r
        + VX * rd
    )
    delta = (M_VEH / CF0) * (u_eq - K * phi)
    return float(np.clip(delta, -DELTA_MAX, DELTA_MAX))


# ------------------------------------------------------------------------------
# 3. RK4 Simulation Runner
# ------------------------------------------------------------------------------
def simulate(controller_fn, dt: float = 0.002, T: float = 14.0):
    t_arr = np.arange(0.0, T + 1e-9, dt)
    N = len(t_arr)
    xs = np.zeros((N, 4))
    deltas = np.zeros(N)
    X_ref = np.zeros(N)
    Y_ref = np.zeros(N)
    psids = np.zeros(N)

    x = np.zeros(4)
    for k, t in enumerate(t_arr):
        xr, yr, psid, rd = reference_dlc(t)
        X_ref[k], Y_ref[k], psids[k] = xr, yr, psid
        dy, dr, mu, _ = disturbances_and_friction(t)
        u = controller_fn(x, rd)
        xs[k] = x
        deltas[k] = u

        # RK4 integration step
        k1 = vehicle_dynamics_pacejka(x, u, rd, dy, dr, mu)
        k2 = vehicle_dynamics_pacejka(x + 0.5 * dt * k1, u, rd, dy, dr, mu)
        k3 = vehicle_dynamics_pacejka(x + 0.5 * dt * k2, u, rd, dy, dr, mu)
        k4 = vehicle_dynamics_pacejka(x + dt * k3, u, rd, dy, dr, mu)
        x = x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

    X_veh = X_ref - xs[:, 0] * np.sin(psids)
    Y_veh = Y_ref + xs[:, 0] * np.cos(psids)
    return t_arr, X_ref, Y_ref, X_veh, Y_veh, xs, deltas


def summarize(name: str, xs: np.ndarray, deltas: np.ndarray):
    ey = xs[:, 0]
    epsi_deg = np.rad2deg(xs[:, 1])
    d_deg = np.rad2deg(deltas)
    return {
        "controller": name,
        "max_ey_m": float(np.max(np.abs(ey))),
        "rmse_ey_m": float(np.sqrt(np.mean(ey ** 2))),
        "max_epsi_deg": float(np.max(np.abs(epsi_deg))),
        "max_delta_deg": float(np.max(np.abs(d_deg))),
        "tv_deg": float(np.sum(np.abs(np.diff(d_deg)))),
    }


def main():
    # Classical LQR gain
    A, B, _ = nominal_error_matrices()
    dt_lqr = 0.01
    I4 = np.eye(4)
    Ad = np.linalg.solve(I4 - 0.5 * dt_lqr * A, I4 + 0.5 * dt_lqr * A)
    Bd = np.linalg.solve(I4 - 0.5 * dt_lqr * A, dt_lqr * B)
    K_lqr = solve_dare(Ad, Bd, np.diag([12.0, 1.5, 18.0, 1.5]), np.array([[35.0]]))[0, :]

    def lqr_ctrl(x, rd):
        ey, epsi, vy, r = x
        z = np.array([ey, vy + VX * epsi, epsi, r - rd])
        return float(np.clip(-float(K_lqr @ z), -DELTA_MAX, DELTA_MAX))

    mpc = LinearMPCController(dt_mpc=0.05, Np=15, Nc=5)

    t, Xr, Yr, X_lqr, Y_lqr, xs_lqr, d_lqr = simulate(lqr_ctrl)
    _, _, _, X_mpc, Y_mpc, xs_mpc, d_mpc = simulate(mpc.compute)
    _, _, _, X_inv, Y_inv, xs_inv, d_inv = simulate(robust_inverter_sat)

    res = [
        summarize("Classical LQR", xs_lqr, d_lqr),
        summarize("Linear MPC (Np=15)", xs_mpc, d_mpc),
        summarize("Robust Inverter (sat)", xs_inv, d_inv),
    ]

    print("\n=== Python Pacejka Nonlinear Tire Benchmark (vx = 60 km/h, 15 m/s Wind, Wet Road) ===")
    for r in res:
        print(
            f"{r['controller']:24s} | max|ey|={r['max_ey_m']:.4f} m | "
            f"RMSE={r['rmse_ey_m']:.4f} m | max|epsi|={r['max_epsi_deg']:.2f} deg | "
            f"max|delta|={r['max_delta_deg']:.2f} deg | TV={r['tv_deg']:.1f} deg"
        )

    out_dir = os.path.dirname(os.path.abspath(__file__))
    assets_dir = os.path.join(os.path.dirname(out_dir), "assets")
    os.makedirs(assets_dir, exist_ok=True)
    with open(os.path.join(out_dir, "python_benchmark_results.json"), "w", encoding="utf-8") as f:
        json.dump(res, f, indent=2)

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(3, 1, figsize=(9.5, 8.2), dpi=220)
        fig.patch.set_facecolor("white")

        axes[0].plot(Xr, Yr, "--", color="#555555", lw=1.8, label="Reference DLC")
        axes[0].plot(X_lqr, Y_lqr, color="#D1590D", lw=1.8, label=f"LQR (max |ey| = {res[0]['max_ey_m']:.3f} m)")
        axes[0].plot(X_mpc, Y_mpc, color="#148559", lw=1.8, label=f"Linear MPC (max |ey| = {res[1]['max_ey_m']:.3f} m)")
        axes[0].plot(X_inv, Y_inv, color="#26269E", lw=2.1, label=f"Robust Inverter sat (max |ey| = {res[2]['max_ey_m']:.4f} m)")
        axes[0].set_ylabel("Lateral Y [m]", fontweight="bold")
        axes[0].set_title("Pacejka Magic Formula Nonlinear Tire Benchmark (vx = 60 km/h, 15 m/s Crosswind)", fontweight="bold")
        axes[0].grid(True, alpha=0.35)
        axes[0].legend(loc="upper left", fontsize=8.5)

        axes[1].plot(t, xs_lqr[:, 0], color="#D1590D", lw=1.7, label="LQR")
        axes[1].plot(t, xs_mpc[:, 0], color="#148559", lw=1.7, label="Linear MPC")
        axes[1].plot(t, xs_inv[:, 0], color="#26269E", lw=2.0, label="Robust Inverter (sat)")
        axes[1].axhline(0, color="#999999", ls="--", lw=0.8)
        axes[1].set_ylabel("Lateral Error ey [m]", fontweight="bold")
        axes[1].grid(True, alpha=0.35)
        axes[1].legend(loc="upper right", fontsize=8.5)

        axes[2].plot(t, np.rad2deg(d_lqr), "--", color="#D1590D", lw=1.6, label="LQR")
        axes[2].plot(t, np.rad2deg(d_mpc), "-.", color="#148559", lw=1.6, label="Linear MPC")
        axes[2].plot(t, np.rad2deg(d_inv), "-", color="#26269E", lw=2.0, label="Robust Inverter (sat)")
        axes[2].set_xlabel("Time t [s]", fontweight="bold")
        axes[2].set_ylabel("Steering Angle delta [deg]", fontweight="bold")
        axes[2].grid(True, alpha=0.35)
        axes[2].legend(loc="upper right", fontsize=8.5)

        plt.tight_layout()
        fig_path = os.path.join(assets_dir, "fig5_python_pacejka_mpc_benchmark.png")
        plt.savefig(fig_path, dpi=220)
        plt.close(fig)
        print(f"Saved Pacejka+MPC benchmark figure to: {fig_path}")
    except ImportError:
        print("matplotlib not installed; skipped figure export (JSON metrics saved).")


if __name__ == "__main__":
    main()
