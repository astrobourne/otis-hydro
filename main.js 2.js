// Otis: The Interactive Simulator, https://github.com/astrobourne/otis-hydro
// Copyright (c) 2026 Martin Bourne. MIT licence, see LICENSE.

import { initialiseSimulation, queueCellUpdate, updateConfig } from './hydro.js';
import { presetProblems } from './initial_conditions.js';

let config = initialiseSimulation(presetProblems.droplets);
let nx = config.nx;
let ny = config.ny;

// interaction
const logBox = document.getElementById('logScale');
logBox.addEventListener('change', () => updateConfig({ logScale: logBox.checked }));    

const problemMenu = document.getElementById('problem');
problemMenu.addEventListener('change', () => {
    config = initialiseSimulation(presetProblems[problemMenu.value]);
    nx = config.nx;
    ny = config.ny;
});

const blobRadius = 5;   // in cells, so 20 across
const blobDensity = 4;
const canvas = document.getElementById('sim');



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