// Setup the grid resolution and cell size
const nx = 128;
const ny = 128;
const dx = 1 / nx;      // the box is 1 across

// initialise primitive variable arrays
const rho = new Float64Array(nx * ny);
const vx = new Float64Array(nx * ny);
const vy = new Float64Array(nx * ny);
const P = new Float64Array(nx * ny);

// initialise conserved variable arrays
const px = new Float64Array(nx * ny);
const py = new Float64Array(nx * ny);
const E = new Float64Array(nx * ny);

// initialise integration parameters
let t = 0.0;
let dt = 0.001;
const courant = 0.4;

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

function computeTimeStep() {
    let maxV = 0.0;
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            const c_s = Math.sqrt(gamma * P[k] / rho[k]);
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

// ---------- Go ----------

setInitialConditions();
computeConservedVariables();

function integrationStep() {
    // Placeholder for the integration step of the simulation.
    // This is where you would update rho, vx, vy, and P based on your numerical scheme.
    // For now, we will just increment time.
    t += dt;

    for (let j = 0; j < ny; j++) {
		for (let i = 0; i < nx; i++) {
			const k = index(i, j);
            rho[k] = rho[k] * (1 + dt);
		}
	}
}

let lastTime = 0;
let accumulator = 0;

function animationLoop(time) {
    let frameTime = (time - lastTime) / 1000;
    if (frameTime > 0.05) {
        frameTime = 0.05;
    }
    lastTime = time;
    accumulator += frameTime;
    
    while (accumulator >= dt) {
        integrationStep();
        computeTimeStep();
        accumulator -= dt;
    }
    draw();
    requestAnimationFrame(animationLoop);
}

// first step
draw();
computeTimeStep();
requestAnimationFrame(animationLoop);

