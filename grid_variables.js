// Otis: The Interactive Simulator, https://github.com/astrobourne/otis-hydro
// Copyright (c) 2026 Martin Bourne. MIT licence, see LICENSE.

export const gridVariables = {};

export function initialiseGrid(nx, ny) {
    // initialise primitive variable arrays
    gridVariables.vx = new Float64Array(nx * ny);
    gridVariables.vy = new Float64Array(nx * ny);
    gridVariables.P = new Float64Array(nx * ny);

    // initialise conserved variable arrays
    gridVariables.rho = new Float64Array(nx * ny);
    gridVariables.px = new Float64Array(nx * ny);
    gridVariables.py = new Float64Array(nx * ny);
    gridVariables.E = new Float64Array(nx * ny);

    // initialise change in conserved variable arrays
    gridVariables.drho = new Float64Array(nx * ny);
    gridVariables.dpx = new Float64Array(nx * ny);
    gridVariables.dpy = new Float64Array(nx * ny);
    gridVariables.dE = new Float64Array(nx * ny);

    // initialise gradient arrays
    gridVariables.drho_dx = new Float64Array(nx * ny);
    gridVariables.dvx_dx = new Float64Array(nx * ny);
    gridVariables.dvy_dx = new Float64Array(nx * ny);
    gridVariables.dP_dx = new Float64Array(nx * ny);

    gridVariables.drho_dy = new Float64Array(nx * ny);
    gridVariables.dvx_dy = new Float64Array(nx * ny);
    gridVariables.dvy_dy = new Float64Array(nx * ny);
    gridVariables.dP_dy = new Float64Array(nx * ny);

    // initialise half-step arrays
    gridVariables.rho_half = new Float64Array(nx * ny);
    gridVariables.vx_half = new Float64Array(nx * ny);
    gridVariables.vy_half = new Float64Array(nx * ny);
    gridVariables.P_half = new Float64Array(nx * ny);

    // initialise solid body arrays
    gridVariables.solidBodies = new Uint8Array(nx * ny).fill(0);
    gridVariables.solidBodiesVx = new Float64Array(nx * ny).fill(0);
    gridVariables.solidBodiesVy = new Float64Array(nx * ny).fill(0);
    gridVariables.solidBodiesTemp = new Float64Array(nx * ny).fill(0);
    gridVariables.solidBodiesVxTemp = new Float64Array(nx * ny).fill(0);
    gridVariables.solidBodiesVyTemp = new Float64Array(nx * ny).fill(0);
}
