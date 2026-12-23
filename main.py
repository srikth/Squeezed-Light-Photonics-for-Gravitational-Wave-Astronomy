"""
Squeezed light in a LIGO-like gravitational-wave detector (quantum noise only).

Model: Kimble et al. (2001) input-output relations with an effective
broadband bandwidth, two-photon (quadrature) formalism, a detuned filter
cavity for frequency-dependent squeezing, optical loss and phase noise.
Parameters are approximate and illustrative.

Requires: numpy, matplotlib
"""
import numpy as np
import matplotlib.pyplot as plt

HBAR, C = 1.0546e-34, 2.998e8
L, M = 3995.0, 40.0                 # arm length (m), mirror mass (kg)
W0 = 2 * np.pi * C / 1064e-9        # laser angular frequency
P_ARM = 300e3                       # circulating arm power (W)
GAMMA = 2 * np.pi * 450             # detector bandwidth (rad/s)

SQZ_DB = 12.0                       # squeezing generated at the source
LOSS_IN, LOSS_OUT = 0.10, 0.10      # injection and readout power loss
PHASE_NOISE = 0.020                 # rms squeeze-angle jitter (rad)
FC_LOSS_RATE = 2 * np.pi * 1.0      # filter cavity loss half-width (rad/s)


def coupling(W):
    """Optomechanical coupling K: strength of radiation-pressure noise."""
    return 16 * W0 * P_ARM * GAMMA / (M * L * C * W**2 * (GAMMA**2 + W**2))


def squeezed_cov(db, angle):
    """2x2 covariance in (amplitude, phase) quadratures; vacuum = identity."""
    s = 10 ** (-db / 10)
    c, sn = np.cos(angle), np.sin(angle)
    R = np.array([[c, -sn], [sn, c]])
    return R @ np.diag([1 / s, s]) @ R.T


def filter_cavity(V, W, detuning, gamma_in):
    """Reflect the state off a detuned, lossy cavity at each frequency."""
    def refl(w):
        x = 1j * (w - detuning)
        return -(gamma_in - FC_LOSS_RATE - x) / (gamma_in + FC_LOSS_RATE + x)

    A = np.array([[1, 1], [-1j, 1j]]) / np.sqrt(2)
    D = np.zeros((W.size, 2, 2), complex)
    D[:, 0, 0], D[:, 1, 1] = refl(W), np.conj(refl(-W))
    T = A @ D @ A.conj().T
    TH = np.conj(np.swapaxes(T, 1, 2))
    return T @ V @ TH + (np.eye(2) - T @ TH)      # loss lets vacuum in


def strain_asd(f, mode="vacuum", db=SQZ_DB, loss_in=LOSS_IN, loss_out=LOSS_OUT,
               phase=PHASE_NOISE, fc=None):
    W = 2 * np.pi * f
    K = coupling(W)
    v = np.stack([-K, np.ones_like(K)], axis=1)   # output = phase - K * amplitude

    total = 0
    for jitter in (-phase, phase):                # average over angle jitter
        if mode == "vacuum":
            V = np.broadcast_to(np.eye(2), (f.size, 2, 2))
        else:
            V = np.broadcast_to(squeezed_cov(db, jitter), (f.size, 2, 2))
            if mode == "filter":
                V = filter_cavity(V, W, *fc)
            V = (1 - loss_in) * V + loss_in * np.eye(2)
        total = total + np.einsum("ni,nij,nj->n", v, V, v).real / 2

    noise = total + loss_out / (1 - loss_out)     # readout loss
    h_sql2 = 8 * HBAR / (M * W**2 * L**2)
    return np.sqrt(h_sql2 * noise / (2 * K))


def bns_range_factor(f, asd):
    """Quantity proportional to the binary neutron star inspiral range."""
    y = f ** (-7 / 3) / asd**2
    return np.sqrt(np.sum((y[1:] + y[:-1]) * np.diff(f)) / 2)


def optimise_filter(f):
    """Grid search for the filter-cavity detuning and coupling rate."""
    W = np.linspace(2 * np.pi * 10, 2 * np.pi * 500, 20000)
    w_sql = W[np.argmin(abs(coupling(W) - 1))]
    scales = np.linspace(0.6, 1.5, 19)
    trials = [(sign * a * w_sql / np.sqrt(2), b * w_sql / np.sqrt(2))
              for sign in (1, -1) for a in scales for b in scales]
    return max(trials, key=lambda p: bns_range_factor(f, strain_asd(f, "filter", fc=p)))


def main():
    f = np.logspace(1, np.log10(5000), 600)
    fc = optimise_filter(f)
    print(f"Filter cavity: detuning {fc[0] / 2 / np.pi:.1f} Hz, "
          f"coupling half-width {fc[1] / 2 / np.pi:.1f} Hz")

    curves = {
        "No squeezing": strain_asd(f),
        "Frequency-independent": strain_asd(f, "fixed"),
        "Frequency-dependent": strain_asd(f, "filter", fc=fc),
    }
    ref = curves["No squeezing"]
    ref_range = bns_range_factor(f, ref)
    for name, asd in curves.items():
        gain = 20 * np.log10(ref / asd)
        print(f"{name:23s} gain at 30 Hz {np.interp(30, f, gain):6.2f} dB, "
              f"at 1 kHz {np.interp(1000, f, gain):5.2f} dB, "
              f"BNS range x{bns_range_factor(f, asd) / ref_range:.2f}")

    fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
    for name, asd in curves.items():
        ax[0].loglog(f, asd, label=name)
        ax[1].semilogx(f, 20 * np.log10(ref / asd), label=name)
    ax[0].set(title="Quantum noise", xlabel="Hz", ylabel="strain / √Hz")
    ax[1].set(title="Improvement over vacuum", xlabel="Hz", ylabel="dB")
    ax[0].legend()

    losses = np.linspace(0, 0.4, 40)
    for db in (6, 10, 15):
        gains = [20 * np.log10(strain_asd(np.array([1000.0]))[0] /
                 strain_asd(np.array([1000.0]), "fixed", db=db,
                            loss_in=x / 2, loss_out=x / 2)[0]) for x in losses]
        ax[2].plot(losses * 100, gains, label=f"{db} dB source")
    ax[2].set(title="Loss limits the gain (1 kHz)",
              xlabel="approx. total loss (%)", ylabel="dB")
    ax[2].legend()

    for a in ax:
        a.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("squeezing_results.png", dpi=150)
    plt.show()


if __name__ == "__main__":
    main()
