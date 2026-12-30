# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

using YAML

@testset "Schwarz AHeaD Overlap Dynamic Notched Cylinder HEX8-HEX8" begin
    cp("../examples/ahead/overlap/notched-cylinder/dynamic/notched-cylinder.yaml", "notched-cylinder.yaml"; force=true)
    cp(
        "../examples/ahead/overlap/notched-cylinder/dynamic/notched-cylinder-1.yaml",
        "notched-cylinder-1.yaml";
        force=true,
    )
    cp(
        "../examples/ahead/overlap/notched-cylinder/dynamic/notched-cylinder-2.yaml",
        "notched-cylinder-2.yaml";
        force=true,
    )
    cp("../examples/ahead/overlap/notched-cylinder/notched-cylinder-1.g", "../notched-cylinder-1.g"; force=true)
    cp("../examples/ahead/overlap/notched-cylinder/notched-cylinder-2.g", "../notched-cylinder-2.g"; force=true)
    input_file = "notched-cylinder.yaml"
    params = YAML.load_file(input_file; dicttype=Norma.Parameters)
    params["initial time"] = 0.0
    params["time step"] = 0.01
    params["final time"] = 0.1
    params["name"] = input_file
    sim = Norma.run(params)
    subsims = sim.subsims
    model_1 = subsims[1].model
    model_2 = subsims[2].model

    rm("notched-cylinder.yaml"; force=true)
    rm("notched-cylinder-1.yaml"; force=true)
    rm("notched-cylinder-2.yaml"; force=true)
    rm("../notched-cylinder-1.g"; force=true)
    rm("../notched-cylinder-2.g"; force=true)
    rm("notched-cylinder-1.e"; force=true)
    rm("notched-cylinder-2.e"; force=true)

    min_disp_x_1 = minimum(model_1.displacement[1, :])
    min_disp_y_1 = minimum(model_1.displacement[2, :])
    max_disp_z_1 = maximum(model_1.displacement[3, :])
    min_disp_x_2 = minimum(model_2.displacement[1, :])
    min_disp_y_2 = minimum(model_2.displacement[2, :])
    min_disp_z_2 = minimum(model_2.displacement[3, :])
    avg_stress_1 = average_components(model_1.stress)
    avg_stress_2 = average_components(model_2.stress)

    @test min_disp_x_1 ≈ -1.6007099461888552e-5 atol = 1e-6
    @test min_disp_y_1 ≈ -1.6007073405502337e-5 atol = 1e-6
    @test max_disp_z_1 ≈ 0.00011007952600178977 atol = 1e-6
    @test min_disp_x_2 ≈ -1.6186344441136702e-5 atol = 1e-6
    @test min_disp_y_2 ≈ -1.618628933883204e-5 atol = 1e-6
    @test min_disp_z_2 ≈ 5.1726659805836905e-5 atol = 1e-6
    @test avg_stress_1 ≈ [
        119098.66905646767 119201.64540623137 2.1066238536625747e6 279333.00110998185 280460.3455847958 56808.524330534376
    ] atol = 1.0e1
    @test avg_stress_2 ≈ [
        -101423.59028091333 -101528.52409858494 1.5978905100970943e6 121611.29785378547 122292.56850566593 37011.15803770428
    ] atol = 1.0e1
    @test sim.controller.schwarz_iters ≈ [0, 0, 0, 0, 3, 3, 3, 3, 4, 4] atol = 0
end

@testset "Schwarz AHeaD Overlap Dynamic Notched Cylinder TET10-HEX8" begin
    cp("../examples/ahead/overlap/notched-cylinder/dynamic/notched-cylinder.yaml", "notched-cylinder.yaml"; force=true)
    cp(
        "../examples/ahead/overlap/notched-cylinder/dynamic/notched-cylinder-1.yaml",
        "notched-cylinder-1.yaml";
        force=true,
    )
    cp(
        "../examples/ahead/overlap/notched-cylinder/dynamic/notched-cylinder-2.yaml",
        "notched-cylinder-2.yaml";
        force=true,
    )
    cp("../examples/ahead/overlap/notched-cylinder/notched-cylinder-1-tet10.g", "../notched-cylinder-1.g"; force=true)
    cp("../examples/ahead/overlap/notched-cylinder/notched-cylinder-2.g", "../notched-cylinder-2.g"; force=true)
    input_file = "notched-cylinder.yaml"
    params = YAML.load_file(input_file; dicttype=Norma.Parameters)
    params["initial time"] = 0.0
    params["time step"] = 0.01
    params["final time"] = 0.1
    params["name"] = input_file
    sim = Norma.run(params)
    subsims = sim.subsims
    model_1 = subsims[1].model
    model_2 = subsims[2].model

    rm("notched-cylinder.yaml"; force=true)
    rm("notched-cylinder-1.yaml"; force=true)
    rm("notched-cylinder-2.yaml"; force=true)
    rm("../notched-cylinder-1.g"; force=true)
    rm("../notched-cylinder-2.g"; force=true)
    rm("notched-cylinder-1.e"; force=true)
    rm("notched-cylinder-2.e"; force=true)

    min_disp_x_1 = minimum(model_1.displacement[1, :])
    min_disp_y_1 = minimum(model_1.displacement[2, :])
    max_disp_z_1 = maximum(model_1.displacement[3, :])
    min_disp_x_2 = minimum(model_2.displacement[1, :])
    min_disp_y_2 = minimum(model_2.displacement[2, :])
    min_disp_z_2 = minimum(model_2.displacement[3, :])
    avg_stress_1 = average_components(model_1.stress)
    avg_stress_2 = average_components(model_2.stress)

    @test min_disp_x_1 ≈ -1.6641760701360808e-5 atol = 1e-12
    @test min_disp_y_1 ≈ -1.6641838690927002e-5 atol = 1e-12
    @test max_disp_z_1 ≈ 0.00010484943036122296 atol = 1e-12
    @test min_disp_x_2 ≈ -1.6447476432545085e-5 atol = 1e-12
    @test min_disp_y_2 ≈ -1.6449434811885456e-5 atol = 1e-12
    @test min_disp_z_2 ≈ 4.895677696619555e-5 atol = 1e-12
    @test avg_stress_1 ≈ [
        74560.82869347621 71790.63863004028 1.6802959340361848e6 258977.07642931817 270948.0420204815 75815.92505531998
    ] atol = 1.0e1
    @test avg_stress_2 ≈ [
        -89380.40723267572 -89429.30123976366 1.6857959854455192e6 114357.35483982693 115122.60830857724 34924.16222506717
    ] atol = 1.0e1
    @test sim.controller.schwarz_iters ≈ [0, 0, 0, 0, 0, 2, 2, 2, 2, 2] atol = 0
end
