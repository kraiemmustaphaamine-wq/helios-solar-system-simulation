# Debugging Log — HELIOS

This document records programming errors, unexpected simulation behavior, investigations, and corrective actions during the development of HELIOS.

Each entry documents the problem, its cause, the solution, and whether the solution was verified.

---

## Issue #001 — Incorrect NumPy Import

**Date:** 17 December 2026

**Component:** Python imports

**Status:** Resolved

### Problem
The simulation initially contained an incorrect import statement:

`import runpy as np`

This caused problems because the code used `np` as an alias for NumPy, but the imported module was `runpy`.

### Investigation
The import statements were examined and compared with the modules used throughout the program.

### Root Cause
The wrong Python module had been assigned to the alias `np`.

### Solution
Replaced the incorrect statement with:

`import numpy as np`

### Verification
The required Python libraries were installed, and the simulation executed successfully.

### Lessons Learned
Python aliases must refer to the correct modules. An incorrect import can prevent a program from running even when the rest of the code is valid.

---

## Issue Template

### Issue #XXX — [Short descriptive title]

**Date:** YYYY-MM-DD

**Component:** [Relevant part of the program]

**Status:** Open / Investigating / Resolved

### Problem
Describe what happened. Include the exact error message or unexpected behavior.

### Expected Behavior
Explain what should have happened.

### Investigation
Describe the tests, observations, and reasoning used to identify the cause.

### Root Cause
Explain why the problem occurred. If unknown, write "Not yet identified."

### Solution
Document the change made to address the problem.

### Verification
Explain how the solution was tested and whether the expected behavior was restored.

### Lessons Learned
Record what this issue taught you about programming, physics, or numerical methods.

---

*Only mark an issue as resolved after testing the correction.*
