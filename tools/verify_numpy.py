#!/usr/bin/env python3
"""Differential verification of vql against NumPy (little-endian q_0 = LSB)."""

from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

VQL_ROOT = Path(__file__).resolve().parent.parent
VMODULES_DIR = VQL_ROOT.parent

V_PROBE = r"""
import json2
import math.complex
import vql.algo
import vql.core
import vql.qec
import vql.qis
import vql.sim

struct ComplexOut {
	re f64
	im f64
}

fn to_out(arr []complex.Complex) []ComplexOut {
	mut out := []ComplexOut{len: arr.len}
	for i, c in arr {
		out[i] = ComplexOut{
			re: c.re
			im: c.im
		}
	}
	return out
}

struct ProbeOutput {
	gate_h      []ComplexOut
	gate_rx     []ComplexOut
	gate_cx_01  []ComplexOut
	gate_cx_10  []ComplexOut
	gate_ccx    []ComplexOut
	bell_sv     []ComplexOut
	ghz4_sv     []ComplexOut
	qft3_j3_sv  []ComplexOut
	noisy_dm    []ComplexOut
	reduced_dm  []ComplexOut
	purity       f64
	entropy      f64
	fidelity     f64
	trace_dist   f64
	mps_4q_sv    []ComplexOut
	concurrence  f64
	negativity   f64
	tomo_dm      []ComplexOut
	qec_noise_dm []ComplexOut
}

fn main() {
	cfg := sim.SimulationConfig{
		use_seed: true
		seed:     42
	}
	gh := (core.gate_h(0) or { panic(err) }).matrix() or { panic(err) }
	grx := (core.gate_rx(0, 0.73) or { panic(err) }).matrix() or { panic(err) }
	gcx01 := (core.gate_cx(0, 1) or { panic(err) }).matrix() or { panic(err) }
	gcx10 := (core.gate_cx(1, 0) or { panic(err) }).matrix() or { panic(err) }
	gccx := (core.gate_ccx(0, 1, 2) or { panic(err) }).matrix() or { panic(err) }

	bell := algo.bell_pair(0, 1) or { panic(err) }
	sv_bell := sim.simulate_statevector(bell, cfg) or { panic(err) }

	ghz4 := algo.ghz_state(4) or { panic(err) }
	sv_ghz4 := sim.simulate_statevector(ghz4, cfg) or { panic(err) }

	mut prep3 := core.new_circuit(3, 0) or { panic(err) }
	prep3.x(0) or { panic(err) }
	prep3.x(1) or { panic(err) } // |011> => j = 3 in little-endian
	qft3 := algo.qft(3, true) or { panic(err) }
	c_qft := prep3.compose(qft3) or { panic(err) }
	sv_qft := sim.simulate_statevector(c_qft, cfg) or { panic(err) }

	// Noisy Bell density matrix: depolarizing(0.25) on q0, bit_flip(0.18) on q1, amplitude_damping(0.35) on q0
	dm_clean := sim.density_matrix_from_statevector(sv_bell, cfg) or { panic(err) }
	mut dm_noisy := sim.density_matrix_from_statevector(sv_bell, cfg) or { panic(err) }
	dm_noisy.apply_kraus(sim.depolarizing_channel(0.25) or { panic(err) }, [0]) or { panic(err) }
	dm_noisy.apply_kraus(sim.bit_flip_channel(0.18) or { panic(err) }, [1]) or { panic(err) }
	dm_noisy.apply_kraus(sim.amplitude_damping_channel(0.35) or { panic(err) }, [0]) or { panic(err) }

	reduced := qis.partial_trace(dm_noisy, [1], cfg) or { panic(err) }
	pur := qis.purity(dm_noisy)
	ent := qis.von_neumann_entropy(dm_noisy) or { panic(err) }
	fid := qis.fidelity(dm_clean, dm_noisy) or { panic(err) }
	td := qis.trace_distance(dm_clean, dm_noisy) or { panic(err) }
	conc := qis.concurrence(dm_noisy) or { panic(err) }
	neg := qis.negativity(dm_noisy, [0], cfg) or { panic(err) }
	exps := qis.pauli_tomography_expectations(dm_noisy) or { panic(err) }
	dm_tomo := qis.reconstruct_density_matrix_from_pauli(2, exps, cfg) or { panic(err) }

	// MPS 4-qubit non-adjacent circuit cross-check
	mut mps_c := core.new_circuit(4, 0) or { panic(err) }
	mps_c.h(0) or { panic(err) }
	mps_c.ry(1, 0.7) or { panic(err) }
	mps_c.cx(0, 3) or { panic(err) }
	mps_c.rz(2, 0.5) or { panic(err) }
	mps_c.cx(3, 2) or { panic(err) }
	mps := sim.simulate_mps(mps_c, sim.MpsConfig{ max_bond_dim: 16, sim_cfg: cfg }) or { panic(err) }
	sv_mps := mps.to_statevector(cfg) or { panic(err) }

	// QEC phase_damping + combined_damping + two_qubit_depolarizing check
	mut dm_qec := sim.density_matrix_from_statevector(sv_bell, cfg) or { panic(err) }
	dm_qec.apply_kraus(qec.phase_damping_channel(0.28) or { panic(err) }, [0]) or { panic(err) }
	dm_qec.apply_kraus(qec.combined_damping_channel(0.15, 0.12) or { panic(err) }, [1]) or { panic(err) }
	dm_qec.apply_kraus(qec.two_qubit_depolarizing_channel(0.10) or { panic(err) }, [0, 1]) or { panic(err) }

	out := ProbeOutput{
		gate_h:      to_out(gh)
		gate_rx:     to_out(grx)
		gate_cx_01:  to_out(gcx01)
		gate_cx_10:  to_out(gcx10)
		gate_ccx:    to_out(gccx)
		bell_sv:     to_out(sv_bell.amplitudes)
		ghz4_sv:     to_out(sv_ghz4.amplitudes)
		qft3_j3_sv:  to_out(sv_qft.amplitudes)
		noisy_dm:    to_out(dm_noisy.data)
		reduced_dm:  to_out(reduced.data)
		purity:      pur
		entropy:     ent
		fidelity:    fid
		trace_dist:  td
		mps_4q_sv:   to_out(sv_mps.amplitudes)
		concurrence:  conc
		negativity:   neg
		tomo_dm:      to_out(dm_tomo.data)
		qec_noise_dm: to_out(dm_qec.data)
	}
	println(json2.encode(out))
}
"""


def to_complex_array(items: list[dict[str, float]]) -> np.ndarray:
    return np.array([complex(it["re"], it["im"]) for it in items], dtype=np.complex128)


def apply_single_qubit_kraus_le(
    rho: np.ndarray, kraus_ops: list[np.ndarray], target_q: int, num_qubits: int
) -> np.ndarray:
    # Little-endian: q_{n-1} (MSB) ... q_0 (LSB) in np.kron order
    out = np.zeros_like(rho)
    for k in kraus_ops:
        full = np.array([[1.0 + 0j]])
        for q in reversed(range(num_qubits)):
            op = k if q == target_q else np.eye(2, dtype=np.complex128)
            full = np.kron(full, op)
        out += full @ rho @ full.conj().T
    return out


def run_v_probe() -> dict:
    with tempfile.TemporaryDirectory(prefix="vql_numpy_") as tmp:
        tmp_path = Path(tmp)
        vmod_dir = tmp_path / "vmods"
        vmod_dir.mkdir(parents=True, exist_ok=True)
        (vmod_dir / "vql").symlink_to(VQL_ROOT)
        probe_path = tmp_path / "probe.v"
        bin_path = tmp_path / "probe.bin"
        probe_path.write_text(V_PROBE)

        vmod_env = f"{vmod_dir}:{Path.home() / '.vmodules'}"
        v_cmd = ["v", "-no-parallel", "-cc", "gcc", "-o", str(bin_path), str(probe_path)]
        if shutil.which("systemd-run") and os.environ.get("CI") != "true":
            cmd = [
                "flock",
                "-x",
                "/tmp/vlang_science_v.lock",
                "systemd-run",
                "--user",
                "--scope",
                "--quiet",
                f"--working-directory={tmp_path}",
                "-p",
                "MemoryHigh=1G",
                "-p",
                "MemoryMax=1536M",
                "-p",
                "MemorySwapMax=0",
                "-p",
                "CPUQuota=150%",
                "-p",
                "TasksMax=64",
                "/usr/bin/env",
                "VJOBS=1",
                f"VMODULES={vmod_env}",
                *v_cmd,
            ]
        else:
            cmd = v_cmd

        env = os.environ.copy()
        env["VJOBS"] = "1"
        env["VMODULES"] = vmod_env
        subprocess.run(cmd, cwd=tmp_path, env=env, check=True)
        res = subprocess.run([str(bin_path)], capture_output=True, text=True, check=True)
        return json.loads(res.stdout)


def main() -> int:
    data = run_v_probe()

    # 1. Verify gate matrices & unitarity
    h_ref = (1.0 / math.sqrt(2.0)) * np.array([[1, 1], [1, -1]], dtype=np.complex128)
    rx_ref = np.array(
        [
            [math.cos(0.365), -1j * math.sin(0.365)],
            [-1j * math.sin(0.365), math.cos(0.365)],
        ],
        dtype=np.complex128,
    )
    assert np.allclose(to_complex_array(data["gate_h"]).reshape(2, 2), h_ref, atol=1e-12)
    assert np.allclose(to_complex_array(data["gate_rx"]).reshape(2, 2), rx_ref, atol=1e-12)

    cx01 = to_complex_array(data["gate_cx_01"]).reshape(4, 4)
    cx10 = to_complex_array(data["gate_cx_10"]).reshape(4, 4)
    ccx = to_complex_array(data["gate_ccx"]).reshape(8, 8)
    for mat in (cx01, cx10, ccx):
        assert np.allclose(mat.conj().T @ mat, np.eye(mat.shape[0]), atol=1e-12)
    # Little-endian CX(0, 1): index 1 (q0=1, q1=0) <-> index 3 (q0=1, q1=1)
    cx01_ref = np.array([[1, 0, 0, 0], [0, 0, 0, 1], [0, 0, 1, 0], [0, 1, 0, 0]], dtype=np.complex128)
    assert np.allclose(cx01, cx01_ref, atol=1e-12)

    # 2. Verify Bell, GHZ4, QFT3(|011>)
    bell_ref = np.array([1, 0, 0, 1], dtype=np.complex128) / math.sqrt(2.0)
    assert np.allclose(to_complex_array(data["bell_sv"]), bell_ref, atol=1e-12)

    ghz4_ref = np.zeros(16, dtype=np.complex128)
    ghz4_ref[0] = 1.0 / math.sqrt(2.0)
    ghz4_ref[15] = 1.0 / math.sqrt(2.0)
    assert np.allclose(to_complex_array(data["ghz4_sv"]), ghz4_ref, atol=1e-12)

    j = 3
    qft3_ref = np.array(
        [np.exp(2j * math.pi * j * k / 8.0) / math.sqrt(8.0) for k in range(8)],
        dtype=np.complex128,
    )
    assert np.allclose(to_complex_array(data["qft3_j3_sv"]), qft3_ref, atol=1e-11)

    # 3. Verify noisy density matrix, partial trace, purity, entropy, fidelity, trace distance
    rho_clean = np.outer(bell_ref, bell_ref.conj())
    p_dep = 0.25
    I2 = np.eye(2, dtype=np.complex128)
    X2 = np.array([[0, 1], [1, 0]], dtype=np.complex128)
    Y2 = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
    Z2 = np.array([[1, 0], [0, -1]], dtype=np.complex128)
    dep_ops = [
        math.sqrt(1.0 - p_dep) * I2,
        math.sqrt(p_dep / 3.0) * X2,
        math.sqrt(p_dep / 3.0) * Y2,
        math.sqrt(p_dep / 3.0) * Z2,
    ]
    p_bf = 0.18
    bf_ops = [math.sqrt(1.0 - p_bf) * I2, math.sqrt(p_bf) * X2]
    gam = 0.35
    ad_ops = [
        np.array([[1, 0], [0, math.sqrt(1.0 - gam)]], dtype=np.complex128),
        np.array([[0, math.sqrt(gam)], [0, 0]], dtype=np.complex128),
    ]

    rho = apply_single_qubit_kraus_le(rho_clean, dep_ops, 0, 2)
    rho = apply_single_qubit_kraus_le(rho, bf_ops, 1, 2)
    rho = apply_single_qubit_kraus_le(rho, ad_ops, 0, 2)
    assert np.allclose(to_complex_array(data["noisy_dm"]).reshape(4, 4), rho, atol=1e-11)

    # Trace out q1 (MSB axis in (q1, q0, q1', q0') reshape)
    rho_4d = rho.reshape(2, 2, 2, 2)
    reduced_ref = np.einsum("ijik->jk", rho_4d)
    assert np.allclose(to_complex_array(data["reduced_dm"]).reshape(2, 2), reduced_ref, atol=1e-11)

    purity_ref = float(np.real(np.trace(rho @ rho)))
    evals = np.linalg.eigvalsh(rho)
    evals = evals[evals > 1e-15]
    entropy_ref = float(-np.sum(evals * np.log2(evals)))
    fidelity_ref = float(np.real(bell_ref.conj() @ rho @ bell_ref))
    diff_evals = np.linalg.eigvalsh(rho_clean - rho)
    td_ref = float(0.5 * np.sum(np.abs(diff_evals)))

    assert abs(data["purity"] - purity_ref) < 1e-11
    assert abs(data["entropy"] - entropy_ref) < 1e-10
    assert abs(data["fidelity"] - fidelity_ref) < 1e-10
    assert abs(data["trace_dist"] - td_ref) < 1e-10

    # 4. Verify tomography reconstruction, concurrence, negativity, and MPS 4-qubit statevector
    assert np.allclose(to_complex_array(data["tomo_dm"]).reshape(4, 4), rho, atol=1e-10)

    # Partial transpose of rho over q0 (bit 0)
    rho_pt = rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    pt_evals = np.linalg.eigvalsh(rho_pt)
    neg_ref = float(np.sum(np.maximum(0.0, -pt_evals)))
    assert abs(data["negativity"] - neg_ref) < 1e-10

    # Wootters concurrence
    yy = np.kron(Y2, Y2)
    rho_tilde = yy @ rho.conj() @ yy
    sqrt_r = np.linalg.eigh(rho)
    w_evals = np.maximum(0.0, sqrt_r[0])
    s_rho = sqrt_r[1] @ np.diag(np.sqrt(w_evals)) @ sqrt_r[1].conj().T
    r_evals = np.sqrt(np.maximum(0.0, np.linalg.eigvalsh(s_rho @ rho_tilde @ s_rho)))
    r_sorted = np.sort(r_evals)[::-1]
    conc_ref = max(0.0, float(r_sorted[0] - r_sorted[1] - r_sorted[2] - r_sorted[3]))
    assert abs(data["concurrence"] - conc_ref) < 1e-10

    # MPS 4-qubit circuit differential check
    def gate_nq(op, target, n):
        out = np.array([[1.0 + 0j]])
        for q in reversed(range(n)):
            out = np.kron(out, op if q == target else I2)
        return out

    def cx_nq(ctrl, tgt, n):
        m = np.zeros((1 << n, 1 << n), dtype=np.complex128)
        for b in range(1 << n):
            nb = b ^ (1 << tgt) if ((b >> ctrl) & 1) else b
            m[nb, b] = 1.0
        return m

    H2 = (1.0 / math.sqrt(2.0)) * np.array([[1, 1], [1, -1]], dtype=np.complex128)
    RY07 = np.array([[math.cos(0.35), -math.sin(0.35)], [math.sin(0.35), math.cos(0.35)]], dtype=np.complex128)
    RZ05 = np.array([[np.exp(-0.25j), 0], [0, np.exp(0.25j)]], dtype=np.complex128)
    psi_mps_ref = np.zeros(16, dtype=np.complex128)
    psi_mps_ref[0] = 1.0
    psi_mps_ref = gate_nq(H2, 0, 4) @ psi_mps_ref
    psi_mps_ref = gate_nq(RY07, 1, 4) @ psi_mps_ref
    psi_mps_ref = cx_nq(0, 3, 4) @ psi_mps_ref
    psi_mps_ref = gate_nq(RZ05, 2, 4) @ psi_mps_ref
    psi_mps_ref = cx_nq(3, 2, 4) @ psi_mps_ref
    assert np.allclose(to_complex_array(data["mps_4q_sv"]), psi_mps_ref, atol=1e-10)

    # 5. Verify QEC phase_damping + combined_damping + two_qubit_depolarizing
    lam_pd = 0.28
    pd_ops = [
        np.array([[1, 0], [0, math.sqrt(1.0 - lam_pd)]], dtype=np.complex128),
        np.array([[0, 0], [0, math.sqrt(lam_pd)]], dtype=np.complex128),
    ]
    gam_c, lam_c = 0.15, 0.12
    ad_c = [
        np.array([[1, 0], [0, math.sqrt(1.0 - gam_c)]], dtype=np.complex128),
        np.array([[0, math.sqrt(gam_c)], [0, 0]], dtype=np.complex128),
    ]
    pd_c = [
        np.array([[1, 0], [0, math.sqrt(1.0 - lam_c)]], dtype=np.complex128),
        np.array([[0, 0], [0, math.sqrt(lam_c)]], dtype=np.complex128),
    ]
    rho_qec = apply_single_qubit_kraus_le(rho_clean, pd_ops, 0, 2)
    rho_qec = apply_single_qubit_kraus_le(rho_qec, ad_c, 1, 2)
    rho_qec = apply_single_qubit_kraus_le(rho_qec, pd_c, 1, 2)
    p2 = 0.10
    paulis = [I2, X2, Y2, Z2]
    rho_dep2 = np.zeros_like(rho_qec)
    for p1_op in paulis:
        for p0_op in paulis:
            op2 = np.kron(p1_op, p0_op)
            w = (1.0 - p2) if (p1_op is I2 and p0_op is I2) else (p2 / 15.0)
            rho_dep2 += w * (op2 @ rho_qec @ op2.conj().T)
    assert np.allclose(to_complex_array(data["qec_noise_dm"]).reshape(4, 4), rho_dep2, atol=1e-10)

    print("verify_numpy: ALL DIFFERENTIAL CHECKS PASSED (max tol <= 1e-10)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
