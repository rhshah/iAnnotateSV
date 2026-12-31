# How it works

How a run turns two breakpoints into genes, sites and a fusion. Each page explains one idea, with a figure and real rows from the goldens.

- **Run flow**

  ---

  The steps of a run, from the SV file to the output files, and what each step writes.
- **Coordinates**

  ---

  1-based input positions, 0-based genePred starts, and the one conversion at load.
- **Sites and zones**

  ---

  The zone of a breakpoint, its site text, and the distance in that text.
- **Strands**

  ---

  Read strands (`0`, `1`) and transcript strands (`+`, `-`), and why they differ.
- **Fusions and frame**

  ---

  How the `fusion` text is decided, and when it gives a frame.
