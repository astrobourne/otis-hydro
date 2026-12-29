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
    } else if (solver === 'hllc') {
        function getContactState(rho, vx, vy, P, E, waveSpeed, waveSpeedContact, dim) {
            if (dim === 'x') {
                const rhoContact = rho * (waveSpeed - vx) / (waveSpeed - waveSpeedContact);
                return [
                    rhoContact,
                    rhoContact * waveSpeedContact,
                    rhoContact * vy,
                    rhoContact * (E / rho + (waveSpeedContact - vx) * (waveSpeedContact + P / (rho * (waveSpeed - vx))))
                ]
            } else if (dim === 'y') {
                const rhoContact = rho * (waveSpeed - vy) / (waveSpeed - waveSpeedContact);
                return [
                    rhoContact,
                    rhoContact * vx,
                    rhoContact * waveSpeedContact,
                    rhoContact * (E / rho + (waveSpeedContact - vy) * (waveSpeedContact + P / (rho * (waveSpeed - vy))))
                ]
            } else {
                throw new Error("Invalid dimension specified. Use 'x' or 'y'.");
            }
        }

        function computeFluxesAtFaces(stateLeft, stateRight, dim, fluxOut) { 
            let waveSpeedLeft = 0;
            let waveSpeedRight = 0;
            let waveSpeedContact = 0;
            const csLeft = getSoundSpeedFromState(stateLeft);
            const csRight = getSoundSpeedFromState(stateRight);
            if (dim === 'x') {
                waveSpeedLeft = Math.min(stateLeft[1] - csLeft, stateRight[1] - csRight);
                waveSpeedRight = Math.max(stateLeft[1] + csLeft, stateRight[1] + csRight);
                waveSpeedContact = (stateRight[3] - stateLeft[3] + stateLeft[1] * (waveSpeedLeft - stateLeft[1]) * stateLeft[0] - stateRight[1] * (waveSpeedRight - stateRight[1]) * stateRight[0]) / (stateLeft[0] * (waveSpeedLeft - stateLeft[1]) - stateRight[0] * (waveSpeedRight - stateRight[1]));
            } else if (dim === 'y') {
                waveSpeedLeft = Math.min(stateLeft[2] - csLeft, stateRight[2] - csRight);
                waveSpeedRight = Math.max(stateLeft[2] + csLeft, stateRight[2] + csRight);
                waveSpeedContact = (stateRight[3] - stateLeft[3] + stateLeft[2] * (waveSpeedLeft - stateLeft[2]) * stateLeft[0] - stateRight[2] * (waveSpeedRight - stateRight[2]) * stateRight[0]) / (stateLeft[0] * (waveSpeedLeft - stateLeft[2]) - stateRight[0] * (waveSpeedRight - stateRight[2]));
            } else {
                throw new Error("Invalid dimension specified. Use 'x' or 'y'.");
            }

            if (waveSpeedLeft >= 0) {
                const fluxLeft = computeFluxes(stateLeft, dim);
                fluxOut[0] = fluxLeft[0];
                fluxOut[1] = fluxLeft[1];
                fluxOut[2] = fluxLeft[2];
                fluxOut[3] = fluxLeft[3];
            } else if (waveSpeedContact >= 0) {
                const fluxLeft = computeFluxes(stateLeft, dim);
                const conservedLeft = getConservedQFromState(stateLeft);
                const contactState = getContactState(stateLeft[0], stateLeft[1], stateLeft[2], stateLeft[3], getEFromState(stateLeft), waveSpeedLeft, waveSpeedContact, dim);
                fluxOut[0] = fluxLeft[0] + waveSpeedLeft * (contactState[0] - conservedLeft[0]);
                fluxOut[1] = fluxLeft[1] + waveSpeedLeft * (contactState[1] - conservedLeft[1]);
                fluxOut[2] = fluxLeft[2] + waveSpeedLeft * (contactState[2] - conservedLeft[2]);
                fluxOut[3] = fluxLeft[3] + waveSpeedLeft * (contactState[3] - conservedLeft[3]);
            } else if (waveSpeedRight > 0) {
                const fluxRight = computeFluxes(stateRight, dim);
                const conservedRight = getConservedQFromState(stateRight); 
                const contactState = getContactState(stateRight[0], stateRight[1], stateRight[2], stateRight[3], getEFromState(stateRight), waveSpeedRight, waveSpeedContact, dim);
                fluxOut[0] = fluxRight[0] + waveSpeedRight * (contactState[0] - conservedRight[0]);
                fluxOut[1] = fluxRight[1] + waveSpeedRight * (contactState[1] - conservedRight[1]);
                fluxOut[2] = fluxRight[2] + waveSpeedRight * (contactState[2] - conservedRight[2]);
                fluxOut[3] = fluxRight[3] + waveSpeedRight * (contactState[3] - conservedRight[3]);
            } else {
                const fluxRight = computeFluxes(stateRight, dim);
                fluxOut[0] = fluxRight[0];
                fluxOut[1] = fluxRight[1];
                fluxOut[2] = fluxRight[2];
                fluxOut[3] = fluxRight[3];
            }
        }
        return { computeFluxesAtFaces };
    } else {
        throw new Error("Invalid solver specified. Use 'rusanov'.");
    }
}