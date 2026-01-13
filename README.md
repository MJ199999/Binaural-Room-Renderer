# Block-Based Binaural Spatial Audio Renderer (MATLAB)

## Overview
This project implements a block-based binaural rendering pipeline for dynamic spatial audio. The goal is to study how spatial auditory cues such as distance, delay, and direction are constructed and combined at the signal-processing level, rather than to produce a finalized rendering engine.

The system is designed for controlled experimentation and analysis of spatial perception mechanisms.

## System Pipeline
For each processing block, the system performs the following steps:

1. **Trajectory Update**
   - Reads the current sound source position from a predefined movement path.

2. **Distance-Based Processing**
   - Computes distance-dependent delay and attenuation.
   - Models propagation delay based on source–listener distance.

3. **Fractional Delay Filtering**
   - Applies FIR-based fractional delay filters to maintain sub-sample timing precision.

4. **Directional Processing**
   - Selects appropriate HRTFs based on the instantaneous source direction.
   - Performs convolution to introduce interaural cues.

5. **Overlap-Add Reconstruction**
   - Accumulates processed blocks to generate a continuous binaural output.

## Key Design Choices
- **Block-Based Processing:**  
  Chosen to reflect real-time audio system constraints and to explicitly observe how spatial cues evolve over time.
  
- **Fractional Delay Implementation:**  
  Enables precise modeling of propagation delay beyond integer sample resolution, which is critical for spatial localization.

- **Dynamic HRTF Selection:**  
  Allows investigation of how changing directional cues interact with distance-based effects.

## Observations and Limitations
While the renderer produces perceptually plausible spatial motion under ideal listening conditions, the implementation highlights a key limitation of analytic spatial audio techniques: spatial quality is highly sensitive to listening assumptions. Small deviations from the reference position can significantly affect localization stability.

This limitation motivated further interest in system-level approaches to spatial audio, including adaptive and perceptually grounded methods that can maintain spatial consistency across a wider listening area.

## Intended Use
This project is intended as:
- A research-oriented prototype
- A platform for studying spatial cue construction
- A foundation for future work on robust and scalable spatial audio systems

It is not intended as a production-ready rendering engine.

## Environment
- MATLAB
- Offline and block-based processing
