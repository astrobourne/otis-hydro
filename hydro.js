// Setup the grid resolution and cell size
const nx = 128;
const ny = 128;
const dx = 1 / nx;      // the box is 1 across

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
const dpx_dx = new Float64Array(nx * ny);
const dpy_dx = new Float64Array(nx * ny);
const dE_dx = new Float64Array(nx * ny);

const drho_dy = new Float64Array(nx * ny);
const dpx_dy = new Float64Array(nx * ny);
const dpy_dy = new Float64Array(nx * ny);
const dE_dy = new Float64Array(nx * ny);

// initialise integration parameters
let t = 0.0;
let dt = 0.001;
const courant = 0.4;
const stepsPerFrame = 5;

// Set physical constants
const gamma = 5/3;

// Cell index mapping function
function index(i, j) {
	return j * nx + i;
}

// Setup initial conditions for kelvin-helmholtz instability. 
function setInitialConditions() {
	for (let j = 0; j < ny; j++) {
		for (let i = 0; i < nx; i++) {
			const k = index(i, j);
			const x = (i + 0.5) * dx;
			const y = (j + 0.5) * dx;
            if (y > 0.25 && y < 0.75) {
                rho[k] = 2.0;
                vx[k] = 0.5;
            } else {
                rho[k] = 1.0;
                vx[k] = -0.5;
            }
            P[k] = 2.5;
            vy[k] = 0.01 * Math.sin(4 * Math.PI * x) 
		}
	}
}

function computeConservedVariables() {
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            px[k] = rho[k] * vx[k];
            py[k] = rho[k] * vy[k];
            E[k] = P[k] / (gamma - 1) + 0.5 * rho[k] * (vx[k] * vx[k] + vy[k] * vy[k]);
        }
    }
}

function updatePrimitiveVariables() {
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            vx[k] = px[k] / rho[k];
            vy[k] = py[k] / rho[k];
            P[k] = (gamma - 1) * (E[k] - 0.5 * rho[k] * (vx[k] * vx[k] + vy[k] * vy[k]));
        }
    }
}

function calculateSoundSpeed(k) {
    return Math.sqrt(gamma * P[k] / rho[k]);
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

// Draw density to canvas
const canvas = document.getElementById('sim');
canvas.width = nx;
canvas.height = ny;
const ctx = canvas.getContext('2d');
const image = ctx.createImageData(nx, ny);

function draw() {
	const rhoMin = 0.5;
	const rhoMax = 2.5;

	for (let j = 0; j < ny; j++) {
		for (let i = 0; i < nx; i++) {
			const k = index(i, j);
            let shade = Math.floor((rho[k] - rhoMin) / (rhoMax - rhoMin) * 255);
            if (shade < 0) {
                shade = 0;
            } else if (shade > 255) {
                shade = 255;
            }
            const pixel_start = 4 * index(i, ny - 1 - j);
            image.data[pixel_start + 0] = shade;
            image.data[pixel_start + 1] = shade;
            image.data[pixel_start + 2] = shade;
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
        return 0; // Prevents new extrema
    }
    return (2 * deltaLeft * deltaRight) / (deltaLeft + deltaRight + 1e-10); // Avoid division by zero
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

function computeFluxes(k, dim) {
    let v1, v2;
    if (dim === 'x') {
        v1 = vx[k];
        v2 = vy[k];
    } else if (dim === 'y') {
        v1 = vy[k];
        v2 = vx[k];
    } else {
        throw new Error("Invalid dimension specified. Use 'x' or 'y'.");
    }
    const flux = [
        rho[k] * v1,
        rho[k] * vx[k] * v1,
        rho[k] * vy[k] * v1,
        (E[k] + P[k]) * v1
    ]
    if (dim === 'x') {
        flux[1] += P[k];
    } else if (dim === 'y') {
        flux[2] += P[k];
    }
    return flux;
}

function computeFluxesAtFaces(k0, k1, dim) {
    let fluxLeft = [];
    let fluxRight = [];
    let vMax = 0;
    fluxLeft = computeFluxes(k0, dim);
    fluxRight = computeFluxes(k1, dim);
    if (dim === 'x') {
        vMax = Math.max(Math.abs(vx[k0]) + calculateSoundSpeed(k0), Math.abs(vx[k1]) + calculateSoundSpeed(k1));
    } else if (dim === 'y') {
        vMax = Math.max(Math.abs(vy[k0]) + calculateSoundSpeed(k0), Math.abs(vy[k1]) + calculateSoundSpeed(k1));
    } else {
        throw new Error("Invalid dimension specified. Use 'x' or 'y'.");
    }
        const fluxFace = [
        0.5 * (fluxLeft[0] + fluxRight[0]) - 0.5 * vMax * (rho[k1] - rho[k0]),
        0.5 * (fluxLeft[1] + fluxRight[1]) - 0.5 * vMax * (px[k1] - px[k0]),
        0.5 * (fluxLeft[2] + fluxRight[2]) - 0.5 * vMax * (py[k1] - py[k0]),
        0.5 * (fluxLeft[3] + fluxRight[3]) - 0.5 * vMax * (E[k1] - E[k0])
    ];
    return fluxFace;
}

// Integration and animation loop

function integrationStep() {
    t += dt;
    for (let j = 0; j < ny; j++) {
		for (let i = 0; i < nx; i++) {
			const k = index(i, j);
            const kRight = index((i + 1) % nx, j);
            const kUp = index(i, (j + 1) % ny);

            const fluxX = computeFluxesAtFaces(k, kRight, 'x');
            const fluxY = computeFluxesAtFaces(k, kUp, 'y');
            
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
    updatePrimitiveVariables();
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

