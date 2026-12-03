"""Finite-ring return probabilities for the full, unprojected PXP Hamiltonian."""

import json

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from pxp import flips, roots


def run(n):
    basis = list(roots(n))
    index = {word:i for i,word in enumerate(basis)}
    rows, cols = [], []
    for i, word in enumerate(basis):
        for bit in flips(word, n):
            rows.append(i)
            cols.append(index[word ^ bit])
    h = csr_matrix((np.ones(len(rows)), (rows,cols)), shape=(len(basis),len(basis)))
    assert (h-h.T).nnz == 0
    output = {}
    for motif in ('0','10','100','10100'):
        if n % len(motif):
            continue
        start = index[int(motif*(n//len(motif)),2)]
        state = np.zeros(len(basis))
        state[start] = 1
        trajectory = expm_multiply(-1j*h, state, start=0, stop=7, num=141, traceA=0)
        assert np.max(np.abs(np.sum(np.abs(trajectory)**2, axis=1)-1)) < 2e-10
        assert abs(abs(trajectory[0,start]) - 1) < 1e-12
        times = np.linspace(0,7,141)
        probability = np.abs(trajectory[:,start])**2
        # Exclude the initial peak; use exactly the same observation window in every run.
        window = np.where(times >= 2)[0]
        best = int(window[np.argmax(probability[window])])
        output[motif] = {'peak_time_on_grid': round(float(times[best]), 4),
                         'return_probability': float(probability[best])}
    return {'length':n,'dimension':len(basis),'max_on_interval_2_to_7_step_0.05':output}


if __name__ == '__main__':
    print(json.dumps([run(n) for n in (10,12,15,20)], indent=2))
