// Otis: The Interactive Simulator, https://github.com/astrobourne/otis-hydro
// Copyright (c) 2026 Martin Bourne. MIT licence, see LICENSE.

import { initialiseSimulation, queueCellUpdate } from './hydro.js';
import { presetProblems } from './initial_conditions.js';

const config = initialiseSimulation(presetProblems.droplets);

// interaction
const logBox = document.getElementById('logScale');
logBox.addEventListener('change', () => { logScale= logBox.checked; });

const problemMenu = document.getElementById('problem');
problemMenu.addEventListener('change', () => initialiseSimulation(presetProblems[problemMenu.value]));

const blobRadius = 5;   // in cells, so 20 across
const blobDensity = 500;
const canvas = document.getElementById('sim');

const nx = config.nx;
const ny = config.ny;

canvas.addEventListener('click', (event) => {
    const box = canvas.getBoundingClientRect();
    const iClick = Math.floor((event.clientX - box.left) / box.width * nx);
    const jClick = Math.floor((1 - (event.clientY - box.top) / box.height) * ny);

    for (let j = jClick - blobRadius; j <= jClick + blobRadius; j++) {
        for (let i = iClick - blobRadius; i <= iClick + blobRadius; i++) {
            const distance = Math.sqrt((i - iClick) ** 2 + (j - jClick) ** 2);
            if (distance < blobRadius) {
                queueCellUpdate(i, j, 'rho', blobDensity);
            }
        }
    }
});