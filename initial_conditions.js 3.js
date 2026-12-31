// Otis: The Interactive Simulator, https://github.com/astrobourne/otis-hydro
// Copyright (c) 2026 Martin Bourne. MIT licence, see LICENSE.

const initialConditions = {
    kelvinHelmholtz: setupKelvinHelmholtz,
    sedovBlastWave: setupSedovBlastWave,
    uniformBox: setupUniformBox,
    rayleighTaylor: setupRayleighTaylor,
    cloud: setupCloud,
    hydrostatic: setupHydrostatic,
    splitAtmosphere: setupSplitAtmosphere,
};

let config;

// Setup initial conditions.
export function setInitialConditions(initialCondition, nx, ny, dx, gridVariables, index, simulationConfig) {
    config = simulationConfig;
    const setupFunction = initialConditions[initialCondition];
    if (!setupFunction) {
        throw new Error('Invalid initial condition specified.');
    }
    const { rho, vx, vy, P, solidBodies } = gridVariables;
    for (let j = 0; j < ny; j++) {
        for (let i = 0; i < nx; i++) {
            const k = index(i, j);
            const x = (i + 0.5) * dx;
            const y = (j + 0.5) * dx;
            [rho[k], vx[k], vy[k], P[k]] = setupFunction(x, y);
            if (config.solidBodiesActive) {
                for (let l = 0; l < config.bodies.length; l++) {
                    const body = config.bodies[l];
                    if (body.isSolid(x, y)) {
                        solidBodies[k] = l + 1; // Mark this cell as a solid body
                        rho[k] = rho[k] / 1000; // Set density to small value for solid body cells
                        vx[k] = 0.0; // Set velocity to zero for solid body cells
                        vy[k] = 0.0;
                    }
                }
            }
        }
    }
}

// Setup initial conditions for kelvin-helmholtz instability.
function setupKelvinHelmholtz(x, y) {
    let rho, vx, vy, P;
    if (y > 0.25 && y < 0.75) {
        rho = 2.0;
        vx = 0.5;
    } else {
        rho = 1.0;
        vx = -0.5;
    }
    P = 2.5;
    vy = 0.1 * Math.sin(4 * Math.PI * x);
    return [rho, vx, vy, P];
}

function setupSedovBlastWave(x, y) {
    let rho = 1.0;
    let vx = 0.0;
    let vy = 0.0;
    let P = 1e-5;

    // Set up a high-pressure region in the centre of the domain
    const r = Math.sqrt((x - 0.5) ** 2 + (y - 0.5) ** 2);
    if (r < 0.05) {
        P = 1000;
    }

    return [rho, vx, vy, P];
}

function setupUniformBox(x, y) {
    const { rho, vx, vy, P } = { rho: 1.0, vx: 0.0, vy: 0.0, P: 1.0, ...config.ICParams };
    return [rho, vx, vy, P];
}

function setupRayleighTaylor(x, y) {
    let rho, vx, vy, P;
    const g = config.uniformGravity;
    if (y > 0.5) {
        rho = 2.0;
    } else {
        rho = 0.5;
    }
    vx = 0.0;
    vy = 0.05 * (1 + Math.cos(16 * Math.PI * x)) * (1 + Math.cos(2 * Math.PI * (y - 0.5)));
    P = 2.5 + g * rho * (y - 0.5);
    if (P < 0) {
        throw new Error(`Pressure is negative at (x=${x}, y=${y}). Check the gravity value.`);
    }

    return [rho, vx, vy, P];
}

function setupHydrostatic(x, y) {
    const g = config.uniformGravity;
    let rho, vx, vy, P;
    rho = 2.0;
    vx = 0.0;
    vy = 0.0;
    P = 2.5 + g * rho * (y - 0.5);
    if (P < 0) {
        throw new Error(`Pressure is negative at (x=${x}, y=${y}). Check the gravity value.`);
    }
    return [rho, vx, vy, P];
}

function setupSplitAtmosphere(x, y) {
    const g = config.uniformGravity;
    let rho, vx, vy, P;
    if (y > 0.5) {
        rho = 0.1;
    } else {
        rho = 2;
    }
    vx = 0.0;
    vy = 0.0;
    P = 2.5 + g * rho * (y - 0.5);
    if (P < 0) {
        throw new Error(`Pressure is negative at (x=${x}, y=${y}). Check the gravity value.`);
    }
    return [rho, vx, vy, P];
}

function setupCloud(x, y) {
    let rho, vx, vy, P;
    const r = Math.sqrt((x - 0.15) ** 2 + (y - 0.125) ** 2);
    if (r < 0.05) {
        rho = 20.0;
    } else {
        rho = 1.0;
    }
    vx = 0.0;
    vy = 0.0;
    P = 1.0;

    return [rho, vx, vy, P];
}

export const presetProblems = {
    rayleighTaylor: {
        initialCondition: 'rayleighTaylor',
        uniformGravity: -2,
        boundaryY: 'reflective',
        boundaryX: 'periodic',
        sourcesActive: false,
        sources: [],
        rhoMin: 0.3,
        rhoMax: 2.2,
        description:
            'Rayleigh-Taylor instability: a dense fluid on top of a lighter fluid in a gravitational field.',
    },
    kelvinHelmholtz: {
        initialCondition: 'kelvinHelmholtz',
        uniformGravity: 0,
        boundaryY: 'periodic',
        boundaryX: 'periodic',
        sourcesActive: false,
        sources: [],
        rhoMin: 0.8,
        rhoMax: 2.2,
        description:
            'Kelvin-Helmholtz instability: two fluids with different densities moving at different velocities.',
    },
    sedovBlastWave: {
        initialCondition: 'sedovBlastWave',
        uniformGravity: 0,
        boundaryY: 'reflective',
        boundaryX: 'reflective',
        sourcesActive: false,
        sources: [],
        rhoMin: 0.01,
        rhoMax: 4,
        description: 'Sedov blast wave: a strong explosion in a uniform medium, with reflective boundaries.',
    },
    jets: {
        initialCondition: 'uniformBox',
        uniformGravity: 0,
        boundaryY: 'periodic',
        boundaryX: 'periodic',
        sourcesActive: true,
        sources: ['jet'],
        rhoMin: 0.01,
        rhoMax: 5,
        description: 'Jets: a uniform medium with a jet source in the centre, with periodic boundaries.',
    },
    cloud: {
        initialCondition: 'cloud',
        nx: 512,
        ny: 128,
        uniformGravity: 0,
        boundaryY: 'periodic',
        boundaryX: 'periodic',
        sourcesActive: true,
        sources: ['wind'],
        rhoMin: 0.01,
        rhoMax: 20,
        description: 'Cloud: a dense cloud in a uniform medium with a wind source and periodic boundaries.',
    },
    droplets: {
        initialCondition: 'hydrostatic',
        uniformGravity: -2,
        boundaryY: 'reflective',
        boundaryX: 'reflective',
        sourcesActive: false,
        cellUpdatesActive: true,
        sources: ['droplets'],
        rhoMin: 0.01,
        rhoMax: 5,
        logScale: false,
        description:
            'Droplets: a hydrostatic atmosphere with reflective boundaries. Click to add droplets of fluid, add more mass by clicking the same spot multiple times.',
    },
    splash: {
        initialCondition: 'splitAtmosphere',
        nx: 148,
        ny: 148,
        uniformGravity: -2,
        boundaryY: 'reflective',
        boundaryX: 'reflective',
        sourcesActive: false,
        cellUpdatesActive: true,
        sources: ['droplets'],
        rhoMin: 0.01,
        rhoMax: 5,
        logScale: true,
        description:
            'Splash: a hydrostatic atmosphere with a low density fluid sat ontop of a denser fluid, with reflective boundaries. Click to add droplets of fluid, add more mass by clicking the same spot multiple times.',
    },
    solidBody: {
        initialCondition: 'uniformBox',
        uniformGravity: 0,
        boundaryY: 'periodic',
        boundaryX: 'periodic',
        //sourcesActive: true,
        //sources: ['wind'],
        solidBodiesActive: true,
        bodies: [
            {
                isSolid: (x, y) => Math.hypot(x - 0.15, y - 0.5) < 0.05,
                velocity: [10, 0],
                colour: [255, 0, 0],
            },
        ],
        rhoMin: 0.01,
        rhoMax: 1,
        ICParams: { vx: 0.0, rho: 0.05 },
        description: 'ToDo',
    },
};
