// Otis: The Interactive Simulator, https://github.com/astrobourne/otis-hydro
// Copyright (c) 2026 Martin Bourne. MIT licence, see LICENSE.

import { initialiseSimulation, queueCellUpdate, updateConfig } from './hydro.js';
import { presetProblems } from './initial_conditions.js';

const problemMenu = document.getElementById('problem');
problemMenu.addEventListener('change', () => {
    config = initialiseSimulation(presetProblems[problemMenu.value]);
    nx = config.nx;
    ny = config.ny;
    logBox.checked = config.logScale;
    description.textContent = config.description;
});

let config = initialiseSimulation(presetProblems[problemMenu.value]);
let nx = config.nx;
let ny = config.ny;

const description = document.getElementById('description');
description.textContent = config.description;

// interaction
const logBox = document.getElementById('logScale');
logBox.addEventListener('change', () => updateConfig({ logScale: logBox.checked }));

const blobRadius = 0.025; // units of box size;
const blobMass = 5.0;
const canvas = document.getElementById('sim');

canvas.addEventListener('click', (event) => {
    const box = canvas.getBoundingClientRect();
    const iClick = Math.floor(((event.clientX - box.left) / box.width) * nx);
    const jClick = Math.floor((1 - (event.clientY - box.top) / box.height) * ny);
    const massFactor = problemMenu.value === 'splash' ? 5.0 : 1; // Adjust mass factor based on the selected problem
    const radiusInCells = Math.floor(blobRadius * nx); // Convert blob radius to cell units
    for (let j = jClick - radiusInCells; j <= jClick + radiusInCells; j++) {
        for (let i = iClick - radiusInCells; i <= iClick + radiusInCells; i++) {
            const distance = Math.sqrt((i - iClick) ** 2 + (j - jClick) ** 2);
            if (distance < radiusInCells) {
                queueCellUpdate(i, j, 'addMass', blobMass * massFactor);
            }
        }
    }
});
