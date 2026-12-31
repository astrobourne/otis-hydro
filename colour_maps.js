// Otis: The Interactive Simulator, https://github.com/astrobourne/otis-hydro
// Copyright (c) 2026 Martin Bourne. MIT licence, see LICENSE.

// inferno, magma, viridis and cividis are sampled from the matplotlib
// colour maps (https://matplotlib.org). inferno, magma and viridis are by
// Nathaniel Smith and Stefan van der Walt, and cividis is by Jamie Nunez,
// Christopher Anderton and Ryan Renslow.

const colourMaps = {
    beagle: [
        [20, 16, 14],
        [120, 66, 30],
        [205, 140, 80],
        [255, 248, 235],
    ],

    friendly: [
        [127, 140, 141],
        [74, 144, 226],
        [245, 166, 35],
        [233, 78, 119],
    ],

    inferno: [
        [0, 0, 4],
        [33, 12, 74],
        [87, 16, 110],
        [138, 34, 106],
        [188, 55, 84],
        [228, 90, 49],
        [249, 142, 9],
        [249, 203, 53],
        [252, 255, 164],
    ],

    magma: [
        [0, 0, 4],
        [29, 17, 71],
        [81, 18, 124],
        [131, 38, 129],
        [183, 55, 121],
        [231, 82, 99],
        [252, 137, 97],
        [254, 196, 136],
        [252, 253, 191],
    ],

    viridis: [
        [68, 1, 84],
        [71, 45, 123],
        [59, 82, 139],
        [44, 114, 142],
        [33, 145, 140],
        [40, 174, 128],
        [94, 201, 98],
        [173, 220, 48],
        [253, 231, 37],
    ],

    cividis: [
        [0, 34, 78],
        [26, 56, 111],
        [67, 78, 108],
        [97, 101, 111],
        [125, 124, 120],
        [155, 148, 118],
        [188, 174, 108],
        [222, 201, 88],
        [254, 232, 56],
    ],

    ice: [
        [3, 5, 18],
        [16, 27, 59],
        [23, 56, 107],
        [26, 93, 151],
        [37, 135, 181],
        [71, 179, 203],
        [139, 216, 222],
        [230, 251, 250],
    ],

    ember: [
        [10, 6, 8],
        [62, 14, 16],
        [130, 28, 16],
        [196, 64, 16],
        [236, 124, 36],
        [250, 190, 96],
        [255, 244, 214],
    ],

    nebula: [
        [8, 6, 24],
        [44, 20, 78],
        [104, 32, 120],
        [176, 52, 128],
        [232, 100, 116],
        [250, 168, 128],
        [255, 236, 204],
    ],

    blueRed: [
        [34, 66, 140],
        [96, 142, 206],
        [186, 210, 234],
        [245, 245, 245],
        [240, 196, 174],
        [212, 116, 92],
        [150, 30, 46],
    ],
};

export function getColour(fraction, map) {
    const colours = colourMaps[map];
    if (!colours) {
        throw new Error('Invalid colour map specified.');
    }
    if (fraction < 0.0) fraction = 0.0;
    if (fraction > 1.0) fraction = 1.0;
    const index = fraction * (colours.length - 1);
    const lowerIndex = Math.floor(index);
    const upperIndex = Math.ceil(index);
    const lowerColour = colours[lowerIndex];
    const upperColour = colours[upperIndex];
    const t = index - lowerIndex;
    const r = Math.round(lowerColour[0] + t * (upperColour[0] - lowerColour[0]));
    const g = Math.round(lowerColour[1] + t * (upperColour[1] - lowerColour[1]));
    const b = Math.round(lowerColour[2] + t * (upperColour[2] - lowerColour[2]));
    return [r, g, b];
}
