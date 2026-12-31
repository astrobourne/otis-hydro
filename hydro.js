// Otis: The Interactive Simulator, https://github.com/astrobourne/otis-hydro
// Copyright (c) 2026 Martin Bourne. MIT licence, see LICENSE.

import { getColour } from './colour_maps.js';
import { initialiseGrid, gridVariables } from './grid_variables.js';
import { setInitialConditions, presetProblems } from './initial_conditions.js';
import { initialiseHelperFunctions, helperFunctions } from './state.js';
import { initialiseSolver } from './solver.js';
import { initialiseGravity } from './gravity.js';

// Setup the grid resolution and cell size
let nx;
let ny;
let dx;
let solver;

let initialCondition;
let sourcesActive, sources, jetActive, windActive;
let cellUpdatesActive;
let solidBodiesActive, bodies;
let uniformGravity;

let boundaryX, boundaryY;

// initialise integration parameters
let t, dt;
let courant;
let timePerFrame;

// Set physical constants
let gamma;

// Set visualization parameters
let rhoMin, rhoMax, logScale;
let colorMap;

let computeFluxesAtFaces;
let vx,
    vy,
    P,
    rho,
    px,
    py,
    E,
    drho,
    dpx,
    dpy,
    dE,
    drho_dx,
    dvx_dx,
    dvy_dx,
    dP_dx,
    drho_dy,
    dvx_dy,
    dvy_dy,
    dP_dy,
    rho_half,
    vx_half,
    vy_half,
    P_half,
    solidBodies,
    solidBodiesOld;
let index,
    getState,
    computeSingleConservedVariable,
    computeConservedVariables,
    updateSinglePrimitiveVariable,
    updatePrimitiveVariables,
    calculateSoundSpeed,
    resetChangeArrays;

let applyGravity = initialiseGravity(uniformGravity, nx, ny);

function computeTimeStep() {
    let maxV = 0.0;
    if (solidBodiesActive) {
        for (let l = 0; l < bodies.length; l++) {
            const body = bodies[l];
            const bodySpeed = Math.hypot(body.velocity[0], body.velocity[1]);
            if (bodySpeed > maxV) {
                maxV = bodySpeed;
            }
        }
    }
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            if (solidBodiesActive && solidBodies[k]) continue;
            const c_s = calculateSoundSpeed(k);
            const v = Math.sqrt(vx[k] * vx[k] + vy[k] * vy[k]) + c_s;
            if (v > maxV) {
                maxV = v;
            }
        }
    }
    dt = (courant * dx) / maxV;
}

let canvas, ctx, image;

function setupCanvas() {
    // Draw density to canvas
    canvas.width = nx;
    canvas.height = ny;
    ctx = canvas.getContext('2d');
    image = ctx.createImageData(nx, ny);
}

function draw() {
    let rhok = 0;
    let rhoMinVal = 0;
    let rhoMaxVal = 0;
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            if (solidBodiesActive && solidBodies[k]) {
                const pixel_start = 4 * index(i, ny - 1 - j);
                const body = bodies[solidBodies[k] - 1];
                image.data[pixel_start + 0] = body.colour[0];
                image.data[pixel_start + 1] = body.colour[1];
                image.data[pixel_start + 2] = body.colour[2];
                image.data[pixel_start + 3] = 255;
                continue; // Skip the rest of the loop for solid body cells
            }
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

            if (solidBodiesActive) {
                if (solidBodies[kLeft]) {
                    kLeft = k;
                }
                if (solidBodies[kRight]) {
                    kRight = k;
                }
                if (solidBodies[kDown]) {
                    kDown = k;
                }
                if (solidBodies[kUp]) {
                    kUp = k;
                }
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
            rho_half[k] = rho[k] - (dt / 2) * (vx[k] * drho_dx[k] + vy[k] * drho_dy[k] + rho[k] * div);
            vx_half[k] = vx[k] - (dt / 2) * (vx[k] * dvx_dx[k] + vy[k] * dvx_dy[k] + dP_dx[k] / rho[k]);
            vy_half[k] =
                vy[k] -
                (dt / 2) * (vx[k] * dvy_dx[k] + vy[k] * dvy_dy[k] + dP_dy[k] / rho[k] - uniformGravity);
            P_half[k] = P[k] - (dt / 2) * (vx[k] * dP_dx[k] + vy[k] * dP_dy[k] + gamma * P[k] * div);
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

const cellUpdates = [];

export function queueCellUpdate(i, j, property, value) {
    if (!cellUpdatesActive) return; // top of queueCellUpdate
    if (i < 0 || i >= nx || j < 0 || j >= ny) {
        console.error(`Invalid cell indices: i=${i}, j=${j}`);
        return;
    }
    cellUpdates.push({ i, j, property, value });
}

function applyCellUpdates() {
    if (!cellUpdatesActive) {
        return;
    }
    for (const update of cellUpdates) {
        const { i, j, property, value } = update;
        const k = index(i, j);
        switch (property) {
            case 'rho':
                rho[k] = value;
                break;
            case 'vx':
                vx[k] = value;
                break;
            case 'vy':
                vy[k] = value;
                break;
            case 'P':
                P[k] = value;
                break;
            case 'addMass': {
                rho[k] += value;
                updateSinglePrimitiveVariable(k);
                break;
            }
            default:
                console.error(`Unknown property: ${property}`);
        }
        computeSingleConservedVariable(k);
    }
    cellUpdates.length = 0; // Clear the updates after applying
}

function addSourceTerms() {
    if (!sourcesActive) {
        return;
    }
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            if (jetActive) {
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
            if (windActive) {
                // Add horizontal wind from left to right across the domain
                if (i == 0) {
                    rho[k] = 0.05;
                    vx[k] = 20.0;
                    vy[k] = 0.0;
                    P[k] = 1.0;
                    computeSingleConservedVariable(k);
                }
            }
        }
    }
}

function updateSolidBodyPositions(dt) {
    if (!solidBodiesActive) {
        return;
    }
    const Lx = nx * dx; // width of the box, put these two above the loops
    const Ly = ny * dx;
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            solidBodiesOld[k] = solidBodies[k];
        }
    }
    solidBodies.fill(0); // Reset solid body array before updating positions
    for (const body of bodies) {
        body.distance[0] += body.velocity[0] * dt;
        body.distance[1] += body.velocity[1] * dt;
    }
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            const x = (i + 0.5) * dx;
            const y = (j + 0.5) * dx;
            for (let l = 0; l < bodies.length; l++) {
                const body = bodies[l];
                let xBody = x - body.distance[0];
                let yBody = y - body.distance[1];
                if (boundaryX === 'periodic') xBody = ((xBody % Lx) + Lx) % Lx;
                if (boundaryY === 'periodic') yBody = ((yBody % Ly) + Ly) % Ly;
                if (body.isSolid(xBody, yBody)) {
                    solidBodies[k] = l + 1;
                    if (boundaryX === 'reflective') {
                        if (i <= 1 && body.velocity[0] < 0) body.hitX = true;
                        if (i >= nx - 2 && body.velocity[0] > 0) body.hitX = true;
                    }
                    if (boundaryY === 'reflective') {
                        if (j <= 1 && body.velocity[1] < 0) body.hitY = true;
                        if (j >= ny - 2 && body.velocity[1] > 0) body.hitY = true;
                    }
                }
            }
        }
    }
    for (const body of bodies) {
        if (body.hitX) body.velocity[0] *= -1;
        if (body.hitY) body.velocity[1] *= -1;
        body.hitX = false;
        body.hitY = false;
    }
    return;
}

const neighbourOffsets = [
    [-1, 0],
    [1, 0],
    [0, -1],
    [0, 1],
    [-1, -1],
    [1, -1],
    [-1, 1],
    [1, 1],
];

function fillEmptyCellsWithNeighbouringValues() {
    if (!solidBodiesActive) {
        return;
    }
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            if (solidBodiesOld[k] && !solidBodies[k]) {
                // This cell was previously a solid body but is now empty
                let rhoSum = 0;
                let vxSum = 0;
                let vySum = 0;
                let PSum = 0;
                let count = 0;
                for (const [di, dj] of neighbourOffsets) {
                    let Di = i + di;
                    let Dj = j + dj;
                    if (boundaryX === 'reflective' && (Di < 0 || Di >= nx)) continue;
                    if (boundaryY === 'reflective' && (Dj < 0 || Dj >= ny)) continue;
                    Di = (Di + nx) % nx;
                    Dj = (Dj + ny) % ny;
                    const kNeighbour = index(Di, Dj);
                    if (!solidBodies[kNeighbour] && !solidBodiesOld[kNeighbour]) {
                        rhoSum += rho[kNeighbour];
                        vxSum += vx[kNeighbour] * rho[kNeighbour]; // Weight by density
                        vySum += vy[kNeighbour] * rho[kNeighbour]; // Weight by density
                        PSum += P[kNeighbour] * rho[kNeighbour]; // Weight by density
                        count += 1;
                    }
                }
                if (count > 0) {
                    rho[k] = rhoSum / count;
                    vx[k] = vxSum / rhoSum; // Normalize by total density
                    vy[k] = vySum / rhoSum; // Normalize by total density
                    P[k] = PSum / rhoSum; // Normalize by total density
                    computeSingleConservedVariable(k);
                }
            }
        }
    }
}

const fluxX = new Float64Array(4);
const fluxY = new Float64Array(4);

function reflectBoundary(stateIn, dim, stateOut, solidBodyVelocity = 0) {
    stateOut[0] = stateIn[0]; // rho remains the same
    stateOut[3] = stateIn[3]; // P remains the same
    if (dim === 'x') {
        stateOut[1] = 2 * solidBodyVelocity - stateIn[1]; // vx is inverted
        stateOut[2] = stateIn[2]; // vy remains the same
    } else if (dim === 'y') {
        stateOut[1] = stateIn[1]; // vx remains the same
        stateOut[2] = 2 * solidBodyVelocity - stateIn[2]; // vy is inverted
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

            if (boundaryX === 'reflective' && i === nx - 1) {
                reflectBoundary(stateAtFaceArrayRight, 'x', stateAtFaceArrayLeft);
            } else if (solidBodiesActive && solidBodies[kRight] && !solidBodies[k]) {
                reflectBoundary(
                    stateAtFaceArrayRight,
                    'x',
                    stateAtFaceArrayLeft,
                    bodies[solidBodies[kRight] - 1].velocity[0],
                );
            } else if (solidBodiesActive && solidBodies[k] && !solidBodies[kRight]) {
                getStateAtFace(kRight, 'left', stateAtFaceArrayLeft);
                reflectBoundary(
                    stateAtFaceArrayLeft,
                    'x',
                    stateAtFaceArrayRight,
                    bodies[solidBodies[k] - 1].velocity[0],
                );
            } else {
                getStateAtFace(kRight, 'left', stateAtFaceArrayLeft);
            }

            getStateAtFace(k, 'up', stateAtFaceArrayUp);

            if (boundaryY === 'reflective' && j === ny - 1) {
                reflectBoundary(stateAtFaceArrayUp, 'y', stateAtFaceArrayDown);
            } else if (solidBodiesActive && solidBodies[kUp] && !solidBodies[k]) {
                reflectBoundary(
                    stateAtFaceArrayUp,
                    'y',
                    stateAtFaceArrayDown,
                    bodies[solidBodies[kUp] - 1].velocity[1],
                );
            } else if (solidBodiesActive && solidBodies[k] && !solidBodies[kUp]) {
                getStateAtFace(kUp, 'down', stateAtFaceArrayDown);
                reflectBoundary(
                    stateAtFaceArrayDown,
                    'y',
                    stateAtFaceArrayUp,
                    bodies[solidBodies[k] - 1].velocity[1],
                );
            } else {
                getStateAtFace(kUp, 'down', stateAtFaceArrayDown);
            }

            computeFluxesAtFaces(stateAtFaceArrayRight, stateAtFaceArrayLeft, 'x', fluxX);
            computeFluxesAtFaces(stateAtFaceArrayUp, stateAtFaceArrayDown, 'y', fluxY);

            if (solidBodiesActive && solidBodies[k]) {
                // If the current cell is a solid body, we don't update it
            } else {
                // Update the current cell based on fluxes
                drho[k] -= (dt / dx) * (fluxX[0] + fluxY[0]);
                dpx[k] -= (dt / dx) * (fluxX[1] + fluxY[1]);
                dpy[k] -= (dt / dx) * (fluxX[2] + fluxY[2]);
                dE[k] -= (dt / dx) * (fluxX[3] + fluxY[3]);
            }

            if ((boundaryX === 'reflective' && i === nx - 1) || (solidBodiesActive && solidBodies[kRight])) {
                // For reflective boundary, we don't update the right ghost cell
            } else {
                drho[kRight] += (dt / dx) * fluxX[0];
                dpx[kRight] += (dt / dx) * fluxX[1];
                dpy[kRight] += (dt / dx) * fluxX[2];
                dE[kRight] += (dt / dx) * fluxX[3];
            }

            if ((boundaryY === 'reflective' && j === ny - 1) || (solidBodiesActive && solidBodies[kUp])) {
                // For reflective boundary, we don't update the top ghost cell
            } else {
                drho[kUp] += (dt / dx) * fluxY[0];
                dpx[kUp] += (dt / dx) * fluxY[1];
                dpy[kUp] += (dt / dx) * fluxY[2];
                dE[kUp] += (dt / dx) * fluxY[3];
            }
        }
    }
    if (boundaryY === 'reflective') {
        for (let i = 0; i < nx; i++) {
            const k = index(i, 0);
            getStateAtFace(k, 'down', stateAtFaceArrayDown);
            reflectBoundary(stateAtFaceArrayDown, 'y', stateAtFaceArrayUp); // Reflective boundary: invert vy for bottom boundary
            computeFluxesAtFaces(stateAtFaceArrayUp, stateAtFaceArrayDown, 'y', fluxY);

            drho[k] += (dt / dx) * fluxY[0];
            dpx[k] += (dt / dx) * fluxY[1];
            dpy[k] += (dt / dx) * fluxY[2];
            dE[k] += (dt / dx) * fluxY[3];
        }
    }
    if (boundaryX === 'reflective') {
        for (let j = 0; j < ny; j++) {
            const k = index(0, j);
            getStateAtFace(k, 'left', stateAtFaceArrayLeft);
            reflectBoundary(stateAtFaceArrayLeft, 'x', stateAtFaceArrayRight); // Reflective boundary: invert vx for left boundary
            computeFluxesAtFaces(stateAtFaceArrayRight, stateAtFaceArrayLeft, 'x', fluxX);

            drho[k] += (dt / dx) * fluxX[0];
            dpx[k] += (dt / dx) * fluxX[1];
            dpy[k] += (dt / dx) * fluxX[2];
            dE[k] += (dt / dx) * fluxX[3];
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
    applyCellUpdates();
    applyGravity(dt);
    updateSolidBodyPositions(dt);
    updatePrimitiveVariables(t);
    fillEmptyCellsWithNeighbouringValues();
    t += dt;
    resetChangeArrays();
}

let frameId = 0;
const maxFrameTime = 50; // milliseconds

function animationLoop() {
    const tNext = t + timePerFrame;
    const start = performance.now();
    while (tNext - t > 1e-12 && performance.now() - start < maxFrameTime) {
        dt = Math.min(dt, tNext - t);
        integrationStep();
        computeTimeStep();
    }
    draw();
    frameId = requestAnimationFrame(animationLoop);
}

function runSimulation() {
    cellUpdates.length = 0;
    cancelAnimationFrame(frameId);
    computeConservedVariables();
    draw();
    computeTimeStep();
    frameId = requestAnimationFrame(animationLoop);
}

const defaultConfig = {
    nx: 192,
    ny: 192,
    solver: 'hllc',
    t: 0.0,
    courant: 0.5,
    gamma: 5 / 3,
    timePerFrame: 0.01,
    initialCondition: 'uniformBox',
    ICParams: {},
    uniformGravity: 0,
    boundaryX: 'periodic',
    boundaryY: 'periodic',
    sourcesActive: false,
    sources: [],
    solidBodiesActive: false,
    bodies: [],
    cellUpdatesActive: false,
    rhoMin: 0.01,
    rhoMax: 5,
    logScale: true,
    colorMap: 'ice',
};

export function initialiseSimulation(simulationConfig, canvasElement = document.getElementById('sim')) {
    const config = { ...defaultConfig, ...simulationConfig };
    nx = config.nx;
    ny = config.ny;
    dx = 1 / Math.max(nx, ny);
    solver = config.solver;
    initialCondition = config.initialCondition;
    sourcesActive = config.sourcesActive;
    sources = config.sources;
    jetActive = sources.includes('jet');
    windActive = sources.includes('wind');
    solidBodiesActive = config.solidBodiesActive;
    bodies = config.bodies.map((body) => ({
        ...body,
        velocity: [...body.velocity],
        distance: [0, 0],
    }));
    for (let l = 0; l < bodies.length; l++) {
        const body = bodies[l];
        if (!body.colour) {
            body.colour = [255, 0, 0]; // Default color red if not specified
        }
        body.distance = [0, 0];
    }
    cellUpdatesActive = config.cellUpdatesActive;
    uniformGravity = config.uniformGravity;
    boundaryX = config.boundaryX;
    boundaryY = config.boundaryY;
    rhoMin = config.rhoMin;
    rhoMax = config.rhoMax;
    t = config.t;
    courant = config.courant;
    timePerFrame = config.timePerFrame;
    gamma = config.gamma;
    logScale = config.logScale;
    colorMap = config.colorMap;

    initialiseGrid(nx, ny);
    initialiseHelperFunctions(nx, ny, gridVariables, gamma);
    computeFluxesAtFaces = initialiseSolver(helperFunctions, solver).computeFluxesAtFaces;

    vx = gridVariables.vx;
    vy = gridVariables.vy;
    P = gridVariables.P;
    rho = gridVariables.rho;
    px = gridVariables.px;
    py = gridVariables.py;
    E = gridVariables.E;
    drho = gridVariables.drho;
    dpx = gridVariables.dpx;
    dpy = gridVariables.dpy;
    dE = gridVariables.dE;
    drho_dx = gridVariables.drho_dx;
    dvx_dx = gridVariables.dvx_dx;
    dvy_dx = gridVariables.dvy_dx;
    dP_dx = gridVariables.dP_dx;
    drho_dy = gridVariables.drho_dy;
    dvx_dy = gridVariables.dvx_dy;
    dvy_dy = gridVariables.dvy_dy;
    dP_dy = gridVariables.dP_dy;
    rho_half = gridVariables.rho_half;
    vx_half = gridVariables.vx_half;
    vy_half = gridVariables.vy_half;
    P_half = gridVariables.P_half;
    solidBodies = gridVariables.solidBodies;
    solidBodiesOld = gridVariables.solidBodiesOld;

    index = helperFunctions.index;
    getState = helperFunctions.getState;
    computeSingleConservedVariable = helperFunctions.computeSingleConservedVariable;
    computeConservedVariables = helperFunctions.computeConservedVariables;
    updateSinglePrimitiveVariable = helperFunctions.updateSinglePrimitiveVariable;
    updatePrimitiveVariables = helperFunctions.updatePrimitiveVariables;
    calculateSoundSpeed = helperFunctions.calculateSoundSpeed;
    resetChangeArrays = helperFunctions.resetChangeArrays;

    canvas = canvasElement;
    setupCanvas();
    setInitialConditions(initialCondition, nx, ny, dx, gridVariables, index, config);
    applyGravity = initialiseGravity(uniformGravity, nx, ny);
    runSimulation();
    return config;
}

const liveSettings = {
    logScale: (value) => {
        logScale = value;
    },
    colorMap: (value) => {
        colorMap = value;
    },
    rhoMin: (value) => {
        rhoMin = value;
    },
    rhoMax: (value) => {
        rhoMax = value;
    },
    timePerFrame: (value) => {
        timePerFrame = value;
    },
    uniformGravity: (value) => {
        uniformGravity = value;
        applyGravity = initialiseGravity(uniformGravity, nx, ny);
    },
};

export function updateConfig(changes) {
    for (const [name, value] of Object.entries(changes)) {
        if (!liveSettings[name]) {
            console.error(`${name} can't be changed while running`);
            continue;
        }
        liveSettings[name](value);
    }
}
