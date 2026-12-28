// Otis: The Interactive Simulator, https://github.com/astrobourne/otis-hydro
// Copyright (c) 2026 Martin Bourne. MIT licence, see LICENSE.

import { getColour } from './colour_maps.js';
import { initialConditions } from './initial_conditions.js';

// Setup the grid resolution and cell size
const nx = 256;
const ny = 256;
const dx = 1 / nx;      // the box is 1 across
const initialCondition = 'kelvinHelmholtz'; // Options: 'kelvinHelmholtz', 'sedovBlastWave', 'uniformBox'   
const sourcesActive = false; // Set to true to activate source terms

// initialise primitive variable arrays
const vx = new Float64Array(nx * ny);
const vy = new Float64Array(nx * ny);
const P = new Float64Array(nx * ny);

// initialise conserved variable arrays
const rho = new Float64Array(nx * ny);
const px = new Float64Array(nx * ny);
const py = new Float64Array(nx * ny);
const E = new Float64Array(nx * ny);

// initialise change in conserved variable arrays
const drho = new Float64Array(nx * ny);
const dpx = new Float64Array(nx * ny);
const dpy = new Float64Array(nx * ny);
const dE = new Float64Array(nx * ny);

// initialise gradient arrays
const drho_dx = new Float64Array(nx * ny);
const dvx_dx = new Float64Array(nx * ny);
const dvy_dx = new Float64Array(nx * ny);
const dP_dx = new Float64Array(nx * ny);

const drho_dy = new Float64Array(nx * ny);
const dvx_dy = new Float64Array(nx * ny);
const dvy_dy = new Float64Array(nx * ny);
const dP_dy = new Float64Array(nx * ny);

// initialise integration parameters
let t = 0.0;
let dt = 0.001;
const courant = 0.5;
const stepsPerFrame = 5;

// Set physical constants
const gamma = 5/3;

// Set visualization parameters
const rhoMin = 0.9;
const rhoMax = 2.1;
const colorMap = 'magma'; // Options: 'beagle', 'friendly'

// Cell index mapping function
function index(i, j) {
	return j * nx + i;
}

// Setup initial conditions for kelvin-helmholtz instability. 
function setInitialConditions() {
    const setupFunction = initialConditions[initialCondition];
    if (!setupFunction) {
        throw new Error("Invalid initial condition specified.");
    }
	for (let j = 0; j < ny; j++) {
		for (let i = 0; i < nx; i++) {
			const k = index(i, j);
			const x = (i + 0.5) * dx;
			const y = (j + 0.5) * dx;
          [rho[k], vx[k], vy[k], P[k]] = setupFunction(x, y);
		}
	}
}

function computeSingleConservedVariable(k) {
    px[k] = rho[k] * vx[k];
    py[k] = rho[k] * vy[k];
    E[k] = P[k] / (gamma - 1) + 0.5 * rho[k] * (vx[k] * vx[k] + vy[k] * vy[k]);
}

function computeConservedVariables() {
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            computeSingleConservedVariable(k);
        }
    }
}

function updateSinglePrimitiveVariable(k) {
    vx[k] = px[k] / rho[k];
    vy[k] = py[k] / rho[k];
    P[k] = (gamma - 1) * (E[k] - 0.5 * rho[k] * (vx[k] * vx[k] + vy[k] * vy[k]));
}

function updatePrimitiveVariables() {
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            updateSinglePrimitiveVariable(k);
            if (!(P[k] > 0 && rho[k] > 0)) {
    throw new Error(`Bad cell at ${i}, ${j}, t = ${t}, rho = ${rho[k]}, P = ${P[k]}`);
}
        }
    }
}

function getSoundSpeedFromState(state) {
    return Math.sqrt(gamma * state[3] / state[0]);
}

function calculateSoundSpeed(k) {
    return getSoundSpeedFromState(getState(k));
}

function computeTimeStep() {
    let maxV = 0.0;
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            const c_s = calculateSoundSpeed(k);
            const v = Math.sqrt(vx[k] * vx[k] + vy[k] * vy[k]) + c_s;
            if (v > maxV) {
                maxV = v;
            }
        }
    }
    dt = courant * dx / maxV;
}

function resetChangeArrays() {
    drho.fill(0);
    dpx.fill(0);
    dpy.fill(0);
    dE.fill(0);
}

function getState(k) {
    return [rho[k], vx[k], vy[k], P[k]];
}

function getEFromState(state) {
    return state[3] / (gamma - 1) + 0.5 * state[0] * (state[1] * state[1] + state[2] * state[2]);
}   

function getConservedQFromState(state) {
    return [state[0], state[0] * state[1], state[0] * state[2], getEFromState(state)];
}

// Draw density to canvas
const canvas = document.getElementById('sim');
canvas.width = nx;
canvas.height = ny;
const ctx = canvas.getContext('2d');
const image = ctx.createImageData(nx, ny);

function draw() {
	for (let j = 0; j < ny; j++) {
		for (let i = 0; i < nx; i++) {
			const k = index(i, j);
            let shade = (rho[k] - rhoMin) / (rhoMax - rhoMin);
            const [r, g, b] = getColour(shade, colorMap);
            const pixel_start = 4 * index(i, ny - 1 - j);
            image.data[pixel_start + 0] = r;
            image.data[pixel_start + 1] = g;
            image.data[pixel_start + 2] = b;
            image.data[pixel_start + 3] = 255;
		}
	}

	ctx.putImageData(image, 0, 0);
}

// Gradients

function computeLimitedSlope(left, center, right) {
    const deltaLeft = center - left;
    const deltaRight = right - center;
    if (deltaLeft * deltaRight <= 0) {
        return 0;
    }
    return (2 * deltaLeft * deltaRight) / (deltaLeft + deltaRight);
}

function computeGradients(quantity, dQuantity_dx, dQuantity_dy) {
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            const kLeft = index((i - 1 + nx) % nx, j);
            const kRight = index((i + 1) % nx, j);
            const kDown = index(i, (j - 1 + ny) % ny);
            const kUp = index(i, (j + 1) % ny);

            // Compute the gradients
            dQuantity_dx[k] = computeLimitedSlope(quantity[kLeft], quantity[k], quantity[kRight]) / dx;
            dQuantity_dy[k] = computeLimitedSlope(quantity[kDown], quantity[k], quantity[kUp]) / dx;
        }
    }
}

// Fluxes

function computeFluxes(state, dim) {
    let v1;
    if (dim === 'x') {
        v1 = state[1];
    } else if (dim === 'y') {
        v1 = state[2];
    } else {
        throw new Error("Invalid dimension specified. Use 'x' or 'y'.");
    }

    const E = getEFromState(state);
    const flux = [
        state[0] * v1,
        state[0] * state[1] * v1,
        state[0] * state[2] * v1,
        (E + state[3]) * v1
    ]
    if (dim === 'x') {
        flux[1] += state[3];
    } else if (dim === 'y') {
        flux[2] += state[3];
    }
    return flux;
}

function computeFluxesAtFaces(stateLeft, stateRight, dim) {
    const conservedLeft = getConservedQFromState(stateLeft);
    const conservedRight = getConservedQFromState(stateRight);  
    let fluxLeft = [];
    let fluxRight = [];
    let vMax = 0;
    fluxLeft = computeFluxes(stateLeft, dim);
    fluxRight = computeFluxes(stateRight, dim);
    if (dim === 'x') {
        vMax = Math.max(Math.abs(stateLeft[1]) + getSoundSpeedFromState(stateLeft), Math.abs(stateRight[1]) + getSoundSpeedFromState(stateRight));
    } else if (dim === 'y') {
        vMax = Math.max(Math.abs(stateLeft[2]) + getSoundSpeedFromState(stateLeft), Math.abs(stateRight[2]) + getSoundSpeedFromState(stateRight));
    } else {
        throw new Error("Invalid dimension specified. Use 'x' or 'y'.");
    }
        const fluxFace = [
        0.5 * (fluxLeft[0] + fluxRight[0]) - 0.5 * vMax * (conservedRight[0] - conservedLeft[0]),
        0.5 * (fluxLeft[1] + fluxRight[1]) - 0.5 * vMax * (conservedRight[1] - conservedLeft[1]),
        0.5 * (fluxLeft[2] + fluxRight[2]) - 0.5 * vMax * (conservedRight[2] - conservedLeft[2]),
        0.5 * (fluxLeft[3] + fluxRight[3]) - 0.5 * vMax * (conservedRight[3] - conservedLeft[3])
    ];
    return fluxFace;
}

function getStateAtFace(k, face) {
    let rho0, vx0, vy0, P0;
    [rho0, vx0, vy0, P0] = getState(k);
    let rho1, vx1, vy1, P1;
    [rho1, vx1, vy1, P1] = getState(k);
    const div = dvx_dx[k] + dvy_dy[k];
    rho1 -= dt/2 * (vx0 * drho_dx[k] + vy0 * drho_dy[k] + rho0 * div);
    vx1 -= dt/2 * (vx0 * dvx_dx[k] + vy0 * dvx_dy[k] + dP_dx[k] / rho1);
    vy1 -= dt/2 * (vx0 * dvy_dx[k] + vy0 * dvy_dy[k] + dP_dy[k] / rho1);
    P1 -= dt/2 * (vx0 * dP_dx[k] + vy0 * dP_dy[k] + gamma * P1 * div);
    if (face === 'left') {
        rho1 -= 0.5 * dx * drho_dx[k];
        vx1 -= 0.5 * dx * dvx_dx[k];
        vy1 -= 0.5 * dx * dvy_dx[k];
        P1 -= 0.5 * dx * dP_dx[k];
    } else if (face === 'right') {
        rho1 += 0.5 * dx * drho_dx[k];
        vx1 += 0.5 * dx * dvx_dx[k];
        vy1 += 0.5 * dx * dvy_dx[k];
        P1 += 0.5 * dx * dP_dx[k];
    } else if (face === 'down') {
        rho1 -= 0.5 * dx * drho_dy[k];
        vx1 -= 0.5 * dx * dvx_dy[k];
        vy1 -= 0.5 * dx * dvy_dy[k];
        P1 -= 0.5 * dx * dP_dy[k];
    } else if (face === 'up') {
        rho1 += 0.5 * dx * drho_dy[k];
        vx1 += 0.5 * dx * dvx_dy[k];
        vy1 += 0.5 * dx * dvy_dy[k];
        P1 += 0.5 * dx * dP_dy[k];
    } else {
        throw new Error("Invalid face specified. Use 'left', 'right', 'down', or 'up'.");
    }
    if (!(rho1 > 0 && P1 > 0)) {
        return getState(k);
    }
    return [rho1, vx1, vy1, P1];
}

// Integration and animation loop

function addSourceTerms() {
    if (!sourcesActive) {
        return;
    }
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            // Add a vertical jet at bottom of the domain
            if (j >= ny / 2 - 2 && j < ny / 2 && i > nx / 2 - 5 && i < nx / 2 + 5) {
                rho[k] = 0.1;
                vx[k] = 0.0;
                vy[k] = -20.0;
                P[k] = 1.0; 
                computeSingleConservedVariable(k);
            }
            if (j >= ny / 2 && j < ny / 2 + 2 && i > nx / 2 - 5 && i < nx / 2 + 5) {
                rho[k] = 0.1;
                vx[k] = 0.0;
                vy[k] = 20.0;
                P[k] = 1.0; 
                computeSingleConservedVariable(k);
            }
        }
    }
}


function integrationStep() {
    computeGradients(rho, drho_dx, drho_dy);
    computeGradients(vx, dvx_dx, dvx_dy);
    computeGradients(vy, dvy_dx, dvy_dy);
    computeGradients(P, dP_dx, dP_dy);
    for (let j = 0; j < ny; j++) {
		for (let i = 0; i < nx; i++) {
			const k = index(i, j);
            const kRight = index((i + 1) % nx, j);
            const kUp = index(i, (j + 1) % ny);

            const fluxX = computeFluxesAtFaces(getStateAtFace(k, 'right'), getStateAtFace(kRight, 'left'), 'x');
            const fluxY = computeFluxesAtFaces(getStateAtFace(k, 'up'), getStateAtFace(kUp, 'down'), 'y');
            
            drho[k] -= dt / dx * (fluxX[0] + fluxY[0]);
            drho[kRight] += dt / dx * fluxX[0];
            drho[kUp] += dt / dx * fluxY[0];

            dpx[k] -= dt / dx * (fluxX[1] + fluxY[1]);
            dpx[kRight] += dt / dx * fluxX[1];
            dpx[kUp] += dt / dx * fluxY[1];

            dpy[k] -= dt / dx * (fluxX[2] + fluxY[2]);
            dpy[kRight] += dt / dx * fluxX[2];
            dpy[kUp] += dt / dx * fluxY[2];

            dE[k] -= dt / dx * (fluxX[3] + fluxY[3]);
            dE[kRight] += dt / dx * fluxX[3];
            dE[kUp] += dt / dx * fluxY[3];
		}
	}
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            rho[k] += drho[k];
            px[k] += dpx[k];
            py[k] += dpy[k];
            E[k] += dE[k];
        }
    }
    addSourceTerms();
    updatePrimitiveVariables();
    t += dt;
    resetChangeArrays();
}

function animationLoop() {    
    for (let i = 0; i < stepsPerFrame; i++) {
        integrationStep();
        computeTimeStep();
    }
    draw();
    requestAnimationFrame(animationLoop);
}



// first step
setInitialConditions();
computeConservedVariables();
draw();
computeTimeStep();
requestAnimationFrame(animationLoop);

