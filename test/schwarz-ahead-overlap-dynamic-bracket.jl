# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

using YAML

# Regression values regenerated 2026-12-31 after the tetrahedral containment
# fix of pull request 267: the overlap transfer from the TET4 meshes had read
# points from elements that did not contain them.

@testset "Schwarz AHeaD Overlap Dynamic Bracket HEX8-TET4 Dissipative Newmark" begin
    cp("../examples/ahead/overlap/bracket/dynamic/bracket.yaml", "bracket.yaml"; force=true)
    cp("../examples/ahead/overlap/bracket/dynamic/bracket-1.yaml", "bracket-1.yaml"; force=true)
    cp("../examples/ahead/overlap/bracket/dynamic/bracket-2.yaml", "bracket-2.yaml"; force=true)
    cp("../examples/ahead/overlap/bracket/bracket-1.g", "../bracket-1.g"; force=true)
    cp("../examples/ahead/overlap/bracket/bracket-2.g", "../bracket-2.g"; force=true)
    input_file = "bracket.yaml"
    params = YAML.load_file(input_file; dicttype=Norma.Parameters)
    params["initial time"] = 0.0
    params["time step"] = 1.0e-5
    params["final time"] = 5.0e-4
    params["name"] = input_file
    sim = Norma.run(params)
    subsims = sim.subsims
    model_bracket1 = subsims[1].model
    model_bracket2 = subsims[2].model

    rm("bracket.yaml"; force=true)
    rm("bracket-1.yaml"; force=true)
    rm("bracket-2.yaml"; force=true)
    rm("../bracket-1.g"; force=true)
    rm("../bracket-2.g"; force=true)
    rm("bracket-1.e"; force=true)
    rm("bracket-2.e"; force=true)

    min_disp_x_bracket1 = minimum(model_bracket1.displacement[1, :])
    min_disp_y_bracket1 = minimum(model_bracket1.displacement[2, :])
    max_disp_z_bracket1 = maximum(model_bracket1.displacement[3, :])
    min_disp_x_bracket2 = minimum(model_bracket2.displacement[1, :])
    min_disp_y_bracket2 = minimum(model_bracket2.displacement[2, :])
    max_disp_z_bracket2 = maximum(model_bracket2.displacement[3, :])
    avg_stress_bracket1 = average_components(model_bracket1.stress)
    avg_stress_bracket2 = average_components(model_bracket2.stress)

    @test min_disp_x_bracket1 ≈ -5.4648728416331616e-5 atol = 1e-12
    @test min_disp_y_bracket1 ≈ -7.878768604349662e-6 atol = 1e-12
    @test max_disp_z_bracket1 ≈ 0.0001364345777576225 atol = 1e-12
    @test min_disp_x_bracket2 ≈ -0.0005141565647649363 atol = 1e-12
    @test min_disp_y_bracket2 ≈ -7.05121987612609e-5 atol = 1e-12
    @test max_disp_z_bracket2 ≈ 0.007615938771266059 atol = 1e-12
    @test avg_stress_bracket1 ≈ [
        624367.2807380758 210811.24802351222 49150.97446627197 -46303.21201907391 6.863778048064657e6 -325246.24210216786
    ] atol = 1.0e1
    @test avg_stress_bracket2 ≈ [
        -4.754001120273333e6 376777.5990619982 3.564896806753767e6 -935478.9612573009 1.7145648812951908e7 -157724.8506523223
    ] atol = 1.0e1
    @test sim.controller.schwarz_iters ≈ [
        2,
        5,
        7,
        9,
        10,
        10,
        9,
        10,
        10,
        13,
        14,
        14,
        10,
        13,
        15,
        15,
        14,
        13,
        11,
        9,
        9,
        10,
        9,
        9,
        8,
        7,
        5,
        7,
        8,
        9,
        9,
        9,
        9,
        9,
        9,
        8,
        6,
        8,
        9,
        10,
        11,
        10,
        9,
        7,
        8,
        10,
        11,
        11,
        10,
        10,
    ] atol = 0
end

@testset "Schwarz AHeaD Overlap Dynamic Bracket TET4-TET4 Dissipative Newmark" begin
    cp("../examples/ahead/overlap/bracket/dynamic/bracket.yaml", "bracket.yaml"; force=true)
    cp("../examples/ahead/overlap/bracket/dynamic/bracket-1.yaml", "bracket-1.yaml"; force=true)
    cp("../examples/ahead/overlap/bracket/dynamic/bracket-2.yaml", "bracket-2.yaml"; force=true)
    cp("../examples/ahead/overlap/bracket/bracket-1-tet.g", "../bracket-1.g"; force=true)
    cp("../examples/ahead/overlap/bracket/bracket-2-tet.g", "../bracket-2.g"; force=true)
    input_file = "bracket.yaml"
    params = YAML.load_file(input_file; dicttype=Norma.Parameters)
    params["initial time"] = 0.0
    params["time step"] = 1.0e-5
    params["final time"] = 5.0e-4
    params["name"] = input_file
    sim = Norma.run(params)
    subsims = sim.subsims
    model_bracket1 = subsims[1].model
    model_bracket2 = subsims[2].model

    rm("bracket.yaml"; force=true)
    rm("bracket-1.yaml"; force=true)
    rm("bracket-2.yaml"; force=true)
    rm("../bracket-1.g"; force=true)
    rm("../bracket-2.g"; force=true)
    rm("bracket-1.e"; force=true)
    rm("bracket-2.e"; force=true)

    min_disp_x_bracket1 = minimum(model_bracket1.displacement[1, :])
    min_disp_y_bracket1 = minimum(model_bracket1.displacement[2, :])
    max_disp_z_bracket1 = maximum(model_bracket1.displacement[3, :])
    min_disp_x_bracket2 = minimum(model_bracket2.displacement[1, :])
    min_disp_y_bracket2 = minimum(model_bracket2.displacement[2, :])
    max_disp_z_bracket2 = maximum(model_bracket2.displacement[3, :])
    avg_stress_bracket1 = average_components(model_bracket1.stress)
    avg_stress_bracket2 = average_components(model_bracket2.stress)

    @test min_disp_x_bracket1 ≈ -0.00013473832509034583 atol = 1e-12
    @test min_disp_y_bracket1 ≈ -6.116752049088736e-5 atol = 1e-12
    @test max_disp_z_bracket1 ≈ 0.0019742083368352726 atol = 1e-12
    @test min_disp_x_bracket2 ≈ -0.0001779003223591043 atol = 1e-12
    @test min_disp_y_bracket2 ≈ -6.321135332155497e-5 atol = 1e-12
    @test max_disp_z_bracket2 ≈ 0.0038218797528568552 atol = 1e-12
    @test avg_stress_bracket1 ≈ [
        1.3612808209661613e6 529022.2624279547 -34547.45970953028 27626.125732069504 2.875911788147271e6 87391.72273235221
    ] atol = 1.0e1
    @test avg_stress_bracket2 ≈ [
        -395829.853083465 318143.6599689767 275452.9760512178 -5016.426070609052 1.6927465121051238e6 -90652.64335544144
    ] atol = 1.0e1
    @test sim.controller.schwarz_iters ≈ [
        2,
        2,
        3,
        3,
        3,
        2,
        2,
        3,
        3,
        3,
        3,
        3,
        3,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        3,
        3,
        3,
        3,
        3,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        3,
        3,
        2,
        2,
        2,
        2,
        2,
        2,
        2,
        3,
        3,
        3,
        3,
        3,
        3,
        2,
        2,
        2,
    ] atol = 0
end
