# Browser interface

Use fastdia by clicking instead of typing commands. Every command and every option has a form; the page shows
the exact command it runs, so you can also copy it into a terminal later.

```mermaid
flowchart LR
    A[Type once:<br/>python tools/gui.py] --> B[Your browser opens<br/>the fastdia page]
    B --> C[Pick a task on the left]
    C --> D[Fill in the form<br/>Browse... picks files]
    D --> E[Press Run]
    E --> F[Watch progress live<br/>QC runs show a verdict]
```

## Start it

In a terminal, in the fastdia folder (after [Getting started](getting-started.md), steps 1 and 2):

```bash
conda activate fastdia
python tools/gui.py
```

Your browser opens the page. Keep the terminal window open while you use it; close it (or press Ctrl+C) to stop.
If the browser does not open, copy the link the terminal prints (it starts with `http://127.0.0.1`).

## What is on the page

| Left menu | What it does |
|---|---|
| **Analyse runs** | Find peptides and proteins in your runs (makes the library the first time) |
| **HeLa QC check** | Check the instrument in seconds, with a clear "looks normal" or "check" verdict |
| **Make a library** | Predict the library for a FASTA once, with DIA-NN or AlphaPeptDeep |
| **Train the QC model** | Make the QC model from many runs; includes an editor for the config file |
| **Check the error rate** | Entrapment test |
| **Compare with DIA-NN** | Run both and compare |
| **All commands** | Every fastdia command and helper script, with all their options |

The most used options are shown first; the rest are under **More options**. Your last entries are remembered.

![HeLa QC check in the browser](gui-qc.png)

## Good to know

- **Work folder** (top of the page): where commands run and where files with a short name, like `report.tsv`,
  are written. Change it with the `…` button, then **Save**.
- It runs on your computer only. Other computers and other web pages cannot use it (it listens only to this
  computer and needs the secret link it opens).
- If a program asks a question while it runs, type the answer in the box above the progress log.
- On a cluster or another computer: `python tools/gui.py --no-browser --port 8765`, then connect with
  `ssh -L 8765:127.0.0.1:8765 user@server` and open the printed link on your own computer.
