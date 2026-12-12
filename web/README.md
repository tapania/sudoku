# Sudoku Lab

Open [index.html](../index.html) directly in a modern browser with
WebAssembly and Web Workers. The file includes the solver, interface
and examples. It needs no server, installation or internet connection.
Keep a copy of any puzzle you want to revisit. Entries live only in
the current page.

## A short tour

1. Step through the classic example with the arrow keys. The first
   three rows show why a single 5 takes six possible orders down to
   two. Click an order to preview the three rows it chooses.
2. Select **Candidates** to see all the stored pencil marks. Select a
   cell to open **Buffers**. Follow a digit across a row band and a
   column stack. Green slots contain the digit. Crossed slots show
   what just disappeared.
3. Pick **New puzzle → Examples → Everest**. Filter the timeline to
   guesses and failures. Compare the failed trial with the state at
   the next backtrack.
4. Switch to **Solve by hand** to use an independent copy of the
   clues. **Practice the six patterns** checks which orders survive
   the written digits alone. A hint runs from your entries and stops
   before a guess. **Print worksheet** prints the original clues and
   six blank patterns to mark up.

## What the replay shows

[solver.c](solver.c) compiles the scalar path in
[engine/sudoku.c](../engine/sudoku.c) with an observer enabled.
Normal native builds discard the observation calls. The browser
records one first-solution search. A separate call with limit two
checks multiplicity, including the missing-digit shortcut.

The observer copies the six band words and 27 box rows. During
projection and singles, the diagram shows the three local rows
before the solver writes them back. The walkthrough selects one
example when the same operation affects several digits. It skips
unchanged visits. A group of three independent boxes is shown in C
order, with queue updates displayed after each box. The default dots
preview the intersection of the current band, stack and box. The
stored candidates can lag behind until a queued box is processed.

The page keeps up to 18,000 intermediate snapshots plus the result
to bound memory on unusually long searches. A shortened trace is
labeled at the end. Cancel a long solve from the progress dialog.
The generator seeds the three diagonal boxes with shuffled digits,
asks C to complete the grid, then tests each clue deletion by counting
up to two. Clue count controls how many blanks to leave.

## Rebuild and test

After changing the C solver or the observer, regenerate the embedded
module with Python 3 and Clang with a wasm32 backend and wasm-ld.
Set `CLANG` to an LLVM Clang executable if the system compiler lacks
that target. The checked-in module was built with LLVM 14.

```sh
python3 web/build.py
make test
node web/test.mjs
```

The test uses Node 18 or newer with no packages. It compares the
embedded solver against the native CLI on the repository's puzzles,
edge cases and generated grids. It checks first witnesses, capped
counts, pattern decoding, trial and backtrack states, and the text
generated for each step.
