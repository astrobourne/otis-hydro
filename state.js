// Otis: The Interactive Simulator, https://github.com/astrobourne/otis-hydro
// Copyright (c) 2026 Martin Bourne. MIT licence, see LICENSE.

export const helperFunctions = {};

export function initialiseHelperFunctions(nx, ny, gridVariables, gamma) {
    const { vx, vy, P, rho, px, py, E, drho, dpx, dpy, dE } = gridVariables;

    helperFunctions.index = function (i, j) {
        return j * nx + i;
    };

    helperFunctions.getState = function (k) {
        return [rho[k], vx[k], vy[k], P[k]];
    };

    helperFunctions.computeSingleConservedVariable = function (k) {
        px[k] = rho[k] * vx[k];
        py[k] = rho[k] * vy[k];
        E[k] = P[k] / (gamma - 1) + 0.5 * rho[k] * (vx[k] * vx[k] + vy[k] * vy[k]);
    };

    helperFunctions.computeConservedVariables = function () {
        for (let j = 0; j < ny; j++) {
            for (let i = 0; i < nx; i++) {
                const k = helperFunctions.index(i, j);
                helperFunctions.computeSingleConservedVariable(k);
            }
        }
    };

    helperFunctions.updateSinglePrimitiveVariable = function (k) {
        vx[k] = px[k] / rho[k];
        vy[k] = py[k] / rho[k];
        P[k] = (gamma - 1) * (E[k] - 0.5 * rho[k] * (vx[k] * vx[k] + vy[k] * vy[k]));
    };

    helperFunctions.updatePrimitiveVariables = function (t) {
        for (let j = 0; j < ny; j++) {
            for (let i = 0; i < nx; i++) {
                const k = helperFunctions.index(i, j);
                helperFunctions.updateSinglePrimitiveVariable(k);
                if (!(P[k] > 0 && rho[k] > 0)) {
                    throw new Error(
                        `Bad cell at ${i}, ${j}, t = ${t}, rho = ${rho[k]}, P = ${P[k]}`,
                    );
                }
            }
        }
    };

    helperFunctions.getSoundSpeedFromState = function (state) {
        return Math.sqrt((gamma * state[3]) / state[0]);
    };

    helperFunctions.calculateSoundSpeed = function (k) {
        return helperFunctions.getSoundSpeedFromState(helperFunctions.getState(k));
    };

    helperFunctions.resetChangeArrays = function () {
        drho.fill(0);
        dpx.fill(0);
        dpy.fill(0);
        dE.fill(0);
    };

    helperFunctions.getEFromState = function (state) {
        return (
            state[3] / (gamma - 1) + 0.5 * state[0] * (state[1] * state[1] + state[2] * state[2])
        );
    };

    helperFunctions.getConservedQFromState = function (state) {
        return [
            state[0],
            state[0] * state[1],
            state[0] * state[2],
            helperFunctions.getEFromState(state),
        ];
    };
}
