import { gridVariables } from './grid_variables.js';

export function initialiseGravity(g, nx, ny) {
    return function applyGravity(dt) {
        if (g === 0.0) {
            return;
        }
        const { py, rho, E } = gridVariables;
        for (let j = 0; j < ny; j++) {
            for (let i = 0; i < nx; i++) {
                const k = j * nx + i;
                const pyOld = py[k];
                py[k] += g * rho[k] * dt;
                E[k] += 0.5 * g * rho[k] * (py[k] + pyOld) * dt;
            }
        }
    }
}