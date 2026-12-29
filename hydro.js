// Otis: The Interactive Simulator, https://github.com/astrobourne/otis-hydro
// Copyright (c) 2026 Martin Bourne. MIT licence, see LICENSE.

import { getColour } from './colour_maps.js';
import { initialiseGrid, gridVariables } from './grid_variables.js';
import { setInitialConditions, presetProblems } from './initial_conditions.js';
import { initialiseHelperFunctions, helperFunctions } from './state.js';
import { initialiseSolver } from './solver.js';
import { initialiseGravity } from './gravity.js';

// Setup the grid resolution and cell size
const nx = 256;
const ny = 256;
const dx = 1 / nx;
const solver = 'hllc'; // Options: 'rusanov', 'hlle', 'hllc'

let problem = 'rayleighTaylor'; // Options: 'rayleighTaylor', 'kelvinHelmholtz', 'sedovBlastWave', 'jets'
let initialCondition = presetProblems[problem].ic;
let sourcesActive = presetProblems[problem].sources;
let uniformGravity = presetProblems[problem].gravity;

let boundaryX = presetProblems[problem].boundaryX; // Options: 'periodic', 'reflective'
let boundaryY = presetProblems[problem].boundaryY; // Options: 'periodic', 'reflective'

// initialise integration parameters
let t = 0.0;
let dt = 0.001;
const courant = 0.5;
const stepsPerFrame = 5;

// Set physical constants
const gamma = 5/3;

// Set visualization parameters
let rhoMin = presetProblems[problem].rhoMin;
let rhoMax = presetProblems[problem].rhoMax;
let logScale = true; // Set to true for logarithmic scaling of density visualization
const colorMap = 'ice'; // Options: 'beagle', 'friendly', 'inferno', 'magma', 'viridis', 'cividis', 'ice', 'ember', 'nebula', 'blueRed'

initialiseGrid(nx, ny);
initialiseHelperFunctions(nx, ny, gridVariables, gamma);
const  { computeFluxesAtFaces } = initialiseSolver(helperFunctions, solver);

const { vx, vy, P, rho, px, py, E, drho, dpx, dpy, dE, drho_dx, dvx_dx, dvy_dx, dP_dx, drho_dy, dvx_dy, dvy_dy, dP_dy, rho_half, vx_half, vy_half, P_half } = gridVariables;
const { index, getState, computeSingleConservedVariable, computeConservedVariables, updatePrimitiveVariables, getSoundSpeedFromState, calculateSoundSpeed, resetChangeArrays, getEFromState, getConservedQFromState } = helperFunctions;

let applyGravity = initialiseGravity(uniformGravity, nx, ny);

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

// Draw density to canvas
const canvas = document.getElementById('sim');
canvas.width = nx;
canvas.height = ny;
const ctx = canvas.getContext('2d');
const image = ctx.createImageData(nx, ny);

function draw() {
    let rhok = 0;
    let rhoMinVal = 0;
    let rhoMaxVal = 0;
	for (let j = 0; j < ny; j++) {
		for (let i = 0; i < nx; i++) {
			const k = index(i, j);
            if (logScale) {
                rhok = Math.log10(rho[k]);
                rhoMinVal = Math.log10(rhoMin);
                rhoMaxVal = Math.log10(rhoMax);
            } else {
                rhok = rho[k];
                rhoMinVal = rhoMin;
                rhoMaxVal = rhoMax;
            }
            let shade = (rhok - rhoMinVal) / (rhoMaxVal - rhoMinVal);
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
            let kLeft = 0;
            let kRight = 0;
            let kDown = 0;
            let kUp = 0;

            if (boundaryX === 'reflective' && i === 0) {
                kLeft = k;
            } else {
                kLeft = index((i - 1 + nx) % nx, j);
            }
            if (boundaryX === 'reflective' && i === nx - 1) {
                kRight = k;
            } else {
                kRight = index((i + 1) % nx, j);
            }

            if (boundaryY === 'reflective' && j === 0) {
                kDown = k;      
            } else {
                kDown = index(i, (j - 1 + ny) % ny);
            }
            if (boundaryY === 'reflective' && j === ny - 1) {
                kUp = k;
            } else {
                kUp = index(i, (j + 1) % ny);
            }

            // Compute the gradients
            dQuantity_dx[k] = computeLimitedSlope(quantity[kLeft], quantity[k], quantity[kRight]) / dx;
            dQuantity_dy[k] = computeLimitedSlope(quantity[kDown], quantity[k], quantity[kUp]) / dx;
        }
    }
}

function calculateHalfStepUpdates(dt) {
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            const div = dvx_dx[k] + dvy_dy[k];
            rho_half[k] = rho[k] - dt/2 * (vx[k] * drho_dx[k] + vy[k] * drho_dy[k] + rho[k] * div);
            vx_half[k] = vx[k] - dt/2 * (vx[k] * dvx_dx[k] + vy[k] * dvx_dy[k] + dP_dx[k] / rho[k]);
            vy_half[k] = vy[k] - dt/2 * (vx[k] * dvy_dx[k] + vy[k] * dvy_dy[k] + dP_dy[k] / rho[k] - uniformGravity);
            P_half[k] = P[k] - dt/2 * (vx[k] * dP_dx[k] + vy[k] * dP_dy[k] + gamma * P[k] * div);
        }
    }
}

const stateAtFaceArrayLeft = new Float64Array(4);
const stateAtFaceArrayRight = new Float64Array(4);
const stateAtFaceArrayDown = new Float64Array(4);
const stateAtFaceArrayUp = new Float64Array(4);

function getStateAtFace(k, face, stateOut) {
    if (face === 'left') {
        stateOut[0] = rho_half[k] - 0.5 * dx * drho_dx[k];
        stateOut[1] = vx_half[k] - 0.5 * dx * dvx_dx[k];
        stateOut[2] = vy_half[k] - 0.5 * dx * dvy_dx[k];
        stateOut[3] = P_half[k] - 0.5 * dx * dP_dx[k];
    } else if (face === 'right') {
        stateOut[0] = rho_half[k] + 0.5 * dx * drho_dx[k];
        stateOut[1] = vx_half[k] + 0.5 * dx * dvx_dx[k];
        stateOut[2] = vy_half[k] + 0.5 * dx * dvy_dx[k];
        stateOut[3] = P_half[k] + 0.5 * dx * dP_dx[k];
    } else if (face === 'down') {
        stateOut[0] = rho_half[k] - 0.5 * dx * drho_dy[k];
        stateOut[1] = vx_half[k] - 0.5 * dx * dvx_dy[k];
        stateOut[2] = vy_half[k] - 0.5 * dx * dvy_dy[k];
        stateOut[3] = P_half[k] - 0.5 * dx * dP_dy[k];
    } else if (face === 'up') {
        stateOut[0] = rho_half[k] + 0.5 * dx * drho_dy[k];
        stateOut[1] = vx_half[k] + 0.5 * dx * dvx_dy[k];
        stateOut[2] = vy_half[k] + 0.5 * dx * dvy_dy[k];
        stateOut[3] = P_half[k] + 0.5 * dx * dP_dy[k];
    } else {
        throw new Error("Invalid face specified. Use 'left', 'right', 'down', or 'up'.");
    }
    if (!(stateOut[0] > 0 && stateOut[3] > 0)) {
        const state = getState(k);
        stateOut[0] = state[0];
        stateOut[1] = state[1];
        stateOut[2] = state[2];
        stateOut[3] = state[3];
    }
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
            if (j >= ny / 2 - 2 && j < ny / 2 && i > nx / 2 - 3 && i < nx / 2 + 3) {
                rho[k] = 0.05;
                vx[k] = 0.0;
                vy[k] = -20.0;
                P[k] = 1.0; 
                computeSingleConservedVariable(k);
            }
            if (j >= ny / 2 && j < ny / 2 + 2 && i > nx / 2 - 3 && i < nx / 2 + 3) {
                rho[k] = 0.05;
                vx[k] = 0.0;
                vy[k] = 20.0;
                P[k] = 1.0; 
                computeSingleConservedVariable(k);
            }
        }
    }
}

const fluxX = new Float64Array(4);
const fluxY = new Float64Array(4);

function reflectBoundary(stateIn, dim, stateOut) {
    stateOut[0] = stateIn[0]; // rho remains the same
    stateOut[3] = stateIn[3]; // P remains the same
    if (dim === 'x') {
        stateOut[1] = -stateIn[1]; // vx is inverted
        stateOut[2] = stateIn[2];  // vy remains the same
    } else if (dim === 'y') {
        stateOut[1] = stateIn[1];  // vx remains the same
        stateOut[2] = -stateIn[2]; // vy is inverted
    } else {
        throw new Error("Invalid dimension specified. Use 'x' or 'y'.");
    }
}

function integrationStep() {
    computeGradients(rho, drho_dx, drho_dy);
    computeGradients(vx, dvx_dx, dvx_dy);
    computeGradients(vy, dvy_dx, dvy_dy);
    computeGradients(P, dP_dx, dP_dy);
    calculateHalfStepUpdates(dt);
    for (let j = 0; j < ny; j++) {
		for (let i = 0; i < nx; i++) {
			const k = index(i, j);
            const kRight = index((i + 1) % nx, j);
            const kUp = index(i, (j + 1) % ny);

            getStateAtFace(k, 'right', stateAtFaceArrayRight);

            if (boundaryX === 'reflective' && i === nx - 1)     {
                reflectBoundary(stateAtFaceArrayRight, 'x', stateAtFaceArrayLeft);
            } else {
                getStateAtFace(kRight, 'left', stateAtFaceArrayLeft);
            }

            getStateAtFace(k, 'up', stateAtFaceArrayUp);

            if (boundaryY === 'reflective' && j === ny - 1) {
                reflectBoundary(stateAtFaceArrayUp, 'y', stateAtFaceArrayDown);
            } else {
                getStateAtFace(kUp, 'down', stateAtFaceArrayDown);
            }

            computeFluxesAtFaces(stateAtFaceArrayRight, stateAtFaceArrayLeft, 'x', fluxX);
            computeFluxesAtFaces(stateAtFaceArrayUp, stateAtFaceArrayDown, 'y', fluxY);

            drho[k] -= dt / dx * (fluxX[0] + fluxY[0]);
            dpx[k] -= dt / dx * (fluxX[1] + fluxY[1]);
            dpy[k] -= dt / dx * (fluxX[2] + fluxY[2]);
            dE[k] -= dt / dx * (fluxX[3] + fluxY[3]);
            
            if (boundaryX === 'reflective' && i === nx - 1) {
                // For reflective boundary, we don't update the right ghost cell
            } else {
                drho[kRight] += dt / dx * fluxX[0];
                dpx[kRight] += dt / dx * fluxX[1];
                dpy[kRight] += dt / dx * fluxX[2];
                dE[kRight] += dt / dx * fluxX[3];
            }
            
            if (boundaryY === 'reflective' && j === ny - 1) {
                // For reflective boundary, we don't update the top ghost cell
            } else {
                drho[kUp] += dt / dx * fluxY[0];
                dpx[kUp] += dt / dx * fluxY[1];
                dpy[kUp] += dt / dx * fluxY[2];
                dE[kUp] += dt / dx * fluxY[3];
            }
		}
	}
    if (boundaryY === 'reflective') {
        for (let i = 0; i < nx; i++) {
            const k = index(i, 0);
            getStateAtFace(k, 'down', stateAtFaceArrayDown);
            reflectBoundary(stateAtFaceArrayDown, 'y', stateAtFaceArrayUp); // Reflective boundary: invert vy for bottom boundary
            computeFluxesAtFaces(stateAtFaceArrayUp, stateAtFaceArrayDown, 'y', fluxY);
            
            drho[k] += dt / dx * fluxY[0];
            dpx[k] += dt / dx * fluxY[1];
            dpy[k] += dt / dx * fluxY[2];
            dE[k] += dt / dx * fluxY[3];
        }
    }
    if (boundaryX === 'reflective') {
        for (let j = 0; j < ny; j++) {
            const k = index(0, j);
            getStateAtFace(k, 'left', stateAtFaceArrayLeft);
            reflectBoundary(stateAtFaceArrayLeft, 'x', stateAtFaceArrayRight); // Reflective boundary: invert vx for left boundary
            computeFluxesAtFaces(stateAtFaceArrayRight, stateAtFaceArrayLeft, 'x', fluxX);
            
            drho[k] += dt / dx * fluxX[0];
            dpx[k] += dt / dx * fluxX[1];
            dpy[k] += dt / dx * fluxX[2];
            dE[k] += dt / dx * fluxX[3];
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
    applyGravity(dt);
    updatePrimitiveVariables(t);
    t += dt;
    resetChangeArrays();
}

let frameId = 0;
function animationLoop() {    
    for (let i = 0; i < stepsPerFrame; i++) {
        integrationStep();
        computeTimeStep();
    }
    draw();
    frameId = requestAnimationFrame(animationLoop);
}

function runSimulation() {
    cancelAnimationFrame(frameId);
    t = 0.0;
    dt = 0.001;
    setInitialConditions(initialCondition, nx, ny, dx, gridVariables, index, uniformGravity);
    computeConservedVariables();
    draw();
    computeTimeStep();
    frameId = requestAnimationFrame(animationLoop);
}

function setupProblem(problem) {
    initialCondition = presetProblems[problem].ic;
    sourcesActive = presetProblems[problem].sources;
    uniformGravity = presetProblems[problem].gravity;
    boundaryX = presetProblems[problem].boundaryX;
    boundaryY = presetProblems[problem].boundaryY;
    uniformGravity = presetProblems[problem].gravity;
    rhoMin = presetProblems[problem].rhoMin;
    rhoMax = presetProblems[problem].rhoMax;
    applyGravity = initialiseGravity(uniformGravity, nx, ny);
    runSimulation();
}

runSimulation();

// interaction
const logBox = document.getElementById('logScale');
logBox.addEventListener('change', () => { logScale = logBox.checked; });

const problemMenu = document.getElementById('problem');
problemMenu.addEventListener('change', () => setupProblem(problemMenu.value));