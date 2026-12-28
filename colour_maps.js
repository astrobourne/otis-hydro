
const colourMaps = {
    beagle: [[20, 16, 14],
            [120, 66, 30],
            [205, 140, 80],
            [255, 248, 235]]
}

export function getColour(fraction, map) {
    const colours = colourMaps[map];
    if (!colours) {
        throw new Error("Invalid colour map specified.");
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