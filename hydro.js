// Setup the grid resolution and cell size
const nx = 128;
const ny = 128;
const dx = 1 / nx;      // the box is 1 across

// initialise primitive variable arrays
const rho = new Float64Array(nx * ny);
const vx = new Float64Array(nx * ny);
const vy = new Float64Array(nx * ny);
const P = new Float64Array(nx * ny);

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
            P[k] = 1.0;
		}
	}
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
            const shade = Math.floor((rho[k] - rhoMin) / (rhoMax - rhoMin) * 255);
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
draw();