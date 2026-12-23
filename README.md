# WaveriderGenerator

<p align="center">
<img height="225" alt="image" src="https://github.com/user-attachments/assets/a52d4c0e-70c5-4a74-b436-0cc953229149" />
<img height="225" alt="image" src="https://github.com/user-attachments/assets/86c9ed86-5d3f-4f8b-bbd0-68ba7e3c3a32" />
</p>

## Background
One of the limitations with hypersonic travel is that vehicles travelling at this speed generate large amounts of drag, making hypersonic travel conditions hard to sustain. One way to reduce the hypersonic drag is to design the aircraft around shock waves. By ensuring shock waves remain attached along the leading edge, waveriders ensure that the high-pressure flow from the lower surface does not leak to the upper surface.

Several methods have been developed for waverider design, beginning in the 1950s with wedge-derived approaches. More recently Li et al. (2023) proposed the leading-edge cone method which generates the waverider surface from a prescribed leading edge geometry. This allows greater freedom for designers to trial unique combinations such as double-swept geometries and provides flexibility in accommodating flight components such as engine intakes. This repository therefore is an independent application of the mathematical methods described by Li et al.

## Implementation & Validation
The leading-edge cone method starts by defining the leading edge geometry and the design shock angle of the aircraft based on the requirements of the designer. To define the leading edge geometry several parameters are introduced which include: length (L), width(d), dihedral angle (Γ), span (b), and the sweep angle (Λ). 

<p align="center">
<img height="225" alt="image" src="https://github.com/user-attachments/assets/6e9b798e-4022-4e01-a3dd-1031d28582d6" />
<img height="225" alt="image" src="https://github.com/user-attachments/assets/88ab0238-f05a-4435-8154-e24ee91292a8" />
</p>

After the leading edge curve is defined, the shock elements of the leading edge cones are calculated with the mathematical expressions established in Li et al. (2023). In the leading edge cone method, once the shock elements are
determined, the curvature characteristics and the corresponding osculating planes are also obtained. Using the curvature information, post-shock flows in the osculating planes can be established using Taylor-Maccoll differential
equations [23]. For points where curvature center does not exist wedge-shock relationships are used instead. The solutions for the post-shock flows can then be used to trace stream-lines that pass through the defined leading edge points, forming the lower surface of the waverider. Finally the upper surface can be formed by tracing the free streamlines from the leading edge.

To validate the results, a simple parabolic leading edge geometry was used and the resulting geometry was tested with an inviscid hypersonic CFD setup in STAR-CCM+. Given that the leading-edge cone methods works by determining the shock surface position, the results from the hypersonic CFD model was expected to produce the same shock geometry. As seen in the figure below, the shape and the position of the predicted shock surface (ICC) strongly aligns with the shock position observed from the CFD. The behavior of the shocks and the strong alignment with the predicted shock surface provide strong evidence that the waverider generation method accurately predicts and captures the shock structure, thereby supporting its validity for designing hypersonic optimized geometries.

<p align="center">
<img height="350" alt="image" src="https://github.com/user-attachments/assets/ddf0c2d0-d55d-46cf-8507-b0cdbdb9270c" />
</p>

## How to use?
1) Download all the Matlab files into a working directory.
2) Open the DoubleSweptLeadingEdgeGenerator.m file.
3) Inside the file change the variables in the Aircraft Variables Declaration section, to modify the shape of the leading edge geometry.
4) When you are done editing, open the streamline_tracer_v7.m file and edit the design conditions.
5) Run the streamline_tracer_v7.m. It will create a waverider shape and plot the results.
6) Check and see if there are any warnings. Not all leading-edge geometries will produce a valid waverider (avoid sharp transitions, that would result in discontinuities).

## Citations
Leading-Edge Cone Method for Waverider Design Zhihao Li, Chongwen Jiang, Shuyao Hu, Chun-Hian Lee, and Siyuan Pi AIAA Journal 2023 61:6, 2331-2346 


