# Two-Phase Simplex Visualization

[Run in your browser](https://pubino.github.io/twophase-sim/).

The browser port uses the eight original structure files and preserves
the Java solver's pivot rules and ordered sparse basis updates.
The stage display tracks the Phase I feasibility search and Phase II
optimization. All eight supplied trusses start with a feasible slack
basis, so they move directly to Phase II. Fast playback advances one
frame per m pivots, where m is the number of balance equations.
The seed can replay a basis sequence. Step advances one pivot.

Preview with `docker-compose up --build preview` on http://localhost:8000.
Run the Java comparison, Python checks, and Chromium tests with
`docker-compose run --build --rm test`. Run the JavaScript checks with
`docker-compose run --build --rm js-check`.


Part of [Prof. Robert Vanderbei's Java Applications](https://pubino.github.io/vanderbei-apps#twophase-sim).

A Java application for visualizing the two-phase simplex algorithm applied to structural optimization problems developed by Prof. Robert Vanderbei, Princeton University.

## Overview

This application demonstrates the two-phase simplex method for solving linear programming problems, specifically applied to truss structure optimization. The visualization shows how the algorithm iteratively finds the optimal structural design by adjusting member strengths.

The two-phase simplex method:
1. **Phase I**: Uses dual simplex pivots to find a feasible basis
2. **Phase II**: Optimizes the objective function starting from the feasible solution

## Features

- Animated visualization of simplex iterations
- Multiple example structures (house, bridges, trusses)
- Configurable animation frequency
- Adjustable strength parameter

## Requirements

- Java 14+ (for running the JAR)
- Java 14+ with `jpackage` (for building macOS app bundle)

## Building

```bash
# Build the JAR file
make jar

# Build macOS .app bundle (unsigned)
make app
```

## Running

```bash
# Run the JAR
make run

# Or run directly
java -jar dist/TwoPhaseSimplex.jar
```

## Usage

1. Select a structure file from the dropdown (house, struct, bridge variants)
2. Set the strength parameter
3. Choose animation frequency ("Every Iteration" or "Every m-th Iteration")
4. Click "Solve" to start the optimization
5. Click "Stop" to halt the animation

## Data File Format

Structure files (`.data`) define the optimization problem:
```
<number of nodes>
<x1> <y1>        # Node coordinates
<x2> <y2>
...
<number of members>
<node_i> <node_j>  # Member connections (0-indexed)
...
<number of loads>
<node> <fx> <fy>   # Applied forces
```

## Example Structures

- `house.data` - Simple house-shaped truss
- `struct1.data`, `struct6.data`, `struct6a.data`, `struct8.data` - Various truss configurations
- `bridge.data`, `bridge2.data`, `bridge3.data` - Bridge structures

## Project Structure

```
twophase-sim/
├── twophase_animate/
│   ├── Simplex.java       # Main application and algorithm
│   ├── house.data         # Example structure files
│   ├── struct*.data
│   └── bridge*.data
├── myutil/
│   ├── AppletFrame.java   # Applet-to-Frame wrapper
│   ├── FileIO.java        # File I/O utilities
│   ├── Format.java        # Number formatting
│   ├── GL.java            # Graphics library helpers
│   ├── GridPanel.java     # Grid layout panel
│   ├── Memory.java        # Memory utilities
│   └── SL.java            # String parsing utilities
├── Makefile               # Build configuration
└── .github/workflows/     # CI/CD configuration
```

## Algorithm

The structural optimization problem is formulated as a linear program where:
- **Decision variables**: Member cross-sectional areas (strengths)
- **Objective**: Minimize total material (sum of length × area)
- **Constraints**: Equilibrium equations at each node, stress limits

The two-phase simplex method solves this LP while the visualization shows the structure evolving toward the optimal design.
