// Otis: The Interactive Simulator, https://github.com/astrobourne/otis-hydro
// Copyright (c) 2026 Martin Bourne. MIT licence, see LICENSE.

export function initialiseSolver(helperFunctions, solver) {
    const { getSoundSpeedFromState, getConservedQFromState, getEFromState } = helperFunctions; 

    // Fluxes
    function computeFluxes(state, dim) {
        let v1;
        if (dim === 'x') {
            v1 = state[1];
        } else if (dim === 'y') {
            v1 = state[2];
        } else {
            throw new Error("Invalid dimension specified. Use 'x' or 'y'.");
        }

        const E = getEFromState(state);
        const flux = [
            state[0] * v1,
            state[0] * state[1] * v1,
            state[0] * state[2] * v1,
            (E + state[3]) * v1
        ]
        if (dim === 'x') {
            flux[1] += state[3];
        } else if (dim === 'y') {
            flux[2] += state[3];
        }
        return flux;
    }

    if (solver === 'rusanov') {
        function computeFluxesAtFaces(stateLeft, stateRight, dim) {
            const conservedLeft = getConservedQFromState(stateLeft);
            const conservedRight = getConservedQFromState(stateRight);  
            let fluxLeft = [];
            let fluxRight = [];
            let vMax = 0;
            fluxLeft = computeFluxes(stateLeft, dim);
            fluxRight = computeFluxes(stateRight, dim);
            if (dim === 'x') {
                vMax = Math.max(Math.abs(stateLeft[1]) + getSoundSpeedFromState(stateLeft), Math.abs(stateRight[1]) + getSoundSpeedFromState(stateRight));
            } else if (dim === 'y') {
                vMax = Math.max(Math.abs(stateLeft[2]) + getSoundSpeedFromState(stateLeft), Math.abs(stateRight[2]) + getSoundSpeedFromState(stateRight));
            } else {
                throw new Error("Invalid dimension specified. Use 'x' or 'y'.");
            }
                const fluxFace = [
                0.5 * (fluxLeft[0] + fluxRight[0]) - 0.5 * vMax * (conservedRight[0] - conservedLeft[0]),
                0.5 * (fluxLeft[1] + fluxRight[1]) - 0.5 * vMax * (conservedRight[1] - conservedLeft[1]),
                0.5 * (fluxLeft[2] + fluxRight[2]) - 0.5 * vMax * (conservedRight[2] - conservedLeft[2]),
                0.5 * (fluxLeft[3] + fluxRight[3]) - 0.5 * vMax * (conservedRight[3] - conservedLeft[3])
            ];
            return fluxFace;
        }
        return { computeFluxesAtFaces };
    } else {
        throw new Error("Invalid solver specified. Use 'rusanov'.");
    }
}