# How it works

How a run turns two breakpoints into genes, sites and a fusion. Each page explains one idea, with a figure and
real rows from the goldens.

<div class="grid cards" markdown>

-   :lucide-workflow:{ .lg .middle } __Run flow__

    ---

    The steps of a run, from the SV file to the output files, and what each step writes.

    [:lucide-arrow-right: Run flow](run-flow.md)

-   :lucide-ruler:{ .lg .middle } __Coordinates__

    ---

    1-based input positions, 0-based genePred starts, and the one conversion at load.

    [:lucide-arrow-right: Coordinates](coordinates.md)

-   :lucide-map-pin:{ .lg .middle } __Sites and zones__

    ---

    The zone of a breakpoint, its site text, and the distance in that text.

    [:lucide-arrow-right: Sites and zones](sites-and-zones.md)

-   :lucide-arrow-left-right:{ .lg .middle } __Strands__

    ---

    Read strands (`0`, `1`) and transcript strands (`+`, `-`), and why they differ.

    [:lucide-arrow-right: Strands](strands.md)

-   :lucide-git-merge:{ .lg .middle } __Fusions and frame__

    ---

    How the `fusion` text is decided, and when it gives a frame.

    [:lucide-arrow-right: Fusions and frame](fusions-and-frame.md)

</div>
