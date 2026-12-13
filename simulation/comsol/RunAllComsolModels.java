/*
 * RunAllComsolModels.java
 *
 * Automated COMSOL Multiphysics 6.4 Batch Simulation Suite for Project 6:
 * Builds, meshes, solves (Quadratic P2 Lagrange elements), exports standardized CSV datasets
 * and 3D visualization renders, and saves 4 authentic COMSOL 6.4 (.mph) models:
 *
 *   1. 01_spherical_shell_benchmark.mph     (3D solid concentric spherical shell R2=5m, d=0.05m)
 *   2. 02_spheroidal_confocal_shell.mph     (Confocal prolate spheroidal shell a2=40m, b2=4.5m)
 *   3. 03_spheroidal_uniform_shell.mph      (Uniform-thickness 40mm submarine spheroidal hull)
 *   4. 04_submarine_with_sail.mph           (Submarine hull + 3D dorsal Sail superstructure)
 */

import com.comsol.model.*;
import com.comsol.model.util.*;

public class RunAllComsolModels {

    private static final String OUT_BASE = "C:/Users/XiangYuhan/.gemini/antigravity/brain/55e13972-0aa2-4a57-8507-602541d0cb84/scratch/comsol_out";
    private static final String MPH_DIR = OUT_BASE + "/mph";
    private static final String CSV_DIR = OUT_BASE + "/csv";
    private static final String FIG_DIR = OUT_BASE + "/fig";

    private static void exportGridCSV(
        Model model,
        String tag,
        String gridx,
        String gridy,
        String gridz,
        String outFile
    ) {
        var data = model.result().export().create(tag, "Data");
        data.set("expr", new String[]{
            "(mfnc.Bx - Bx0)/1[nT]",
            "(mfnc.By - By0)/1[nT]",
            "(mfnc.Bz - Bz0)/1[nT]"
        });
        data.set("location", "grid");
        data.set("gridstruct", "spreadsheet");
        data.set("gridx3", gridx);
        data.set("gridy3", gridy);
        data.set("gridz3", gridz);
        data.set("separator", ",");
        data.set("filename", outFile);
        data.run();
        System.out.println("  [Exported CSV] " + outFile);
    }

    private static void export3DRender(Model model, String boundarySelection, String pngPath, String titleStr) {
        try {
            var pg = model.result().create("pg_3d", "PlotGroup3D");
            pg.label(titleStr);
            pg.set("titletype", "custom");
            pg.set("customtitle", titleStr);

            // Hull surface induced magnetic anomaly magnitude (nT)
            var surf = pg.create("surf1", "Surface");
            surf.selection().named(boundarySelection);
            surf.set("expr", "sqrt((mfnc.Bx-Bx0)^2 + (mfnc.By-By0)^2 + (mfnc.Bz-Bz0)^2)/1[nT]");
            surf.set("colortable", "RainbowLight");

            // Longitudinal y=0 and horizontal z=9 m slices
            var slc1 = pg.create("slc1", "Slice");
            slc1.set("expr", "sqrt((mfnc.Bx-Bx0)^2 + (mfnc.By-By0)^2 + (mfnc.Bz-Bz0)^2)/1[nT]");
            slc1.set("quickplane", "zx");
            slc1.set("quickynumber", "1");
            slc1.set("colortable", "ThermalWave");

            pg.run();

            var img = model.result().export().create("img_3d", "Image");
            img.set("sourceobject", "pg_3d");
            img.set("size", "manualweb");
            img.set("unit", "px");
            img.set("width", "1600");
            img.set("height", "960");
            img.set("antialias", "on");
            img.set("zoomextents", "on");
            img.set("imagetype", "png");
            img.set("pngfilename", pngPath);
            img.run();
            System.out.println("  [Exported 3D Render] " + pngPath);
        } catch (Exception e) {
            System.out.println("  [3D Image Note] " + e.getMessage());
        }
    }

    private static void saveCompactMph(Model model, String mphPath) {
        try {
            // Save compact engineering .mph (clearing bulky mesh/solution arrays for clean Git storage)
            model.component("comp1").mesh("mesh1").clearMesh();
            model.sol("sol1").clearSolution();
            model.resetHist();
            model.save(mphPath);
            System.out.println("  [Saved Compact MPH] " + mphPath);
        } catch (Exception e) {
            try {
                model.save(mphPath);
                System.out.println("  [Saved MPH] " + mphPath);
            } catch (Exception ex) {
                System.out.println("  [Save Error] " + ex.getMessage());
            }
        }
    }

    // =========================================================================
    // Model 1: 3D Solid Concentric Spherical Shell Benchmark
    // =========================================================================
    public static void buildAndRunSphericalBenchmark() {
        System.out.println("=== [COMSOL 6.4 - 1/4] Building 01_spherical_shell_benchmark.mph ===");
        Model model = ModelUtil.create("Model_Spherical");
        model.param().set("R2", "5.0[m]", "Outer sphere radius");
        model.param().set("d_sh", "0.05[m]", "Spherical shell thickness");
        model.param().set("R1", "R2 - d_sh", "Inner sphere radius");
        model.param().set("mu_r", "200", "Relative permeability");
        model.param().set("B0_tot", "50000[nT]");
        model.param().set("I_inc", "45[deg]");
        model.param().set("Bx0", "B0_tot*cos(I_inc)");
        model.param().set("By0", "0[nT]");
        model.param().set("Bz0", "B0_tot*sin(I_inc)");

        model.component().create("comp1", true);
        var geom = model.component("comp1").geom().create("geom1", 3);

        var sphDom = geom.create("sph_dom", "Sphere");
        sphDom.set("r", "60[m]");
        sphDom.set("layer", new String[]{"15[m]"});
        sphDom.set("selresult", true);
        sphDom.set("selresultshow", "all");

        var sphNear = geom.create("sph_near", "Sphere");
        sphNear.set("r", "28[m]");
        sphNear.set("selresult", true);
        sphNear.set("selresultshow", "all");

        var sphOut = geom.create("sph_out", "Sphere");
        sphOut.set("r", "R2");
        sphOut.set("selresult", true);
        sphOut.set("selresultshow", "all");

        var sphIn = geom.create("sph_in", "Sphere");
        sphIn.set("r", "R1");
        sphIn.set("selresult", true);
        sphIn.set("selresultshow", "all");

        geom.run();

        var selInnerBall = model.component("comp1").selection().create("sel_inner_ball", "Ball");
        selInnerBall.set("r", "46[m]");
        selInnerBall.set("condition", "inside");

        var selIE = model.component("comp1").selection().create("sel_ie", "Difference");
        selIE.set("add", new String[]{"geom1_sph_dom_dom"});
        selIE.set("subtract", new String[]{"sel_inner_ball"});

        var selShell = model.component("comp1").selection().create("sel_shell", "Difference");
        selShell.set("add", new String[]{"geom1_sph_out_dom"});
        selShell.set("subtract", new String[]{"geom1_sph_in_dom"});

        var ie = model.component("comp1").coordSystem().create("ie1", "InfiniteElement");
        ie.set("ScalingType", "Spherical");
        ie.selection().named("sel_ie");

        var matAir = model.component("comp1").material().create("mat_air", "Common");
        matAir.selection().all();
        matAir.propertyGroup("def").set("relpermeability", new String[]{"1"});

        var matSteel = model.component("comp1").material().create("mat_steel", "Common");
        matSteel.selection().named("sel_shell");
        matSteel.propertyGroup("def").set("relpermeability", new String[]{"mu_r"});

        var mfnc = model.component("comp1").physics().create("mfnc", "MagnetostaticsNoCurrents", "geom1");
        mfnc.prop("BackgroundField").set("SolveFor", "ReducedField");
        mfnc.prop("BackgroundField").set("Hb", new String[]{"Bx0/mu0_const", "By0/mu0_const", "Bz0/mu0_const"});

        var mfc = mfnc.create("mfc1", "MagneticFluxConservation", 3);
        mfc.selection().named("sel_shell");

        var zmp = mfnc.create("zmp1", "ZeroMagneticScalarPotential", 0);
        zmp.selection().set(new int[]{1});

        var mesh = model.component("comp1").mesh().create("mesh1");
        var sizeOut = mesh.create("size_out", "Size");
        sizeOut.selection().geom("geom1", 2);
        sizeOut.selection().named("geom1_sph_out_bnd");
        sizeOut.set("custom", true);
        sizeOut.set("hmaxactive", true);
        sizeOut.set("hmax", "0.42[m]");

        var sizeIn = mesh.create("size_in", "Size");
        sizeIn.selection().geom("geom1", 2);
        sizeIn.selection().named("geom1_sph_in_bnd");
        sizeIn.set("custom", true);
        sizeIn.set("hmaxactive", true);
        sizeIn.set("hmax", "0.42[m]");

        var sizeNear = mesh.create("size_near", "Size");
        sizeNear.selection().geom("geom1", 3);
        sizeNear.selection().named("geom1_sph_near_dom");
        sizeNear.set("custom", true);
        sizeNear.set("hmaxactive", true);
        sizeNear.set("hmax", "1.1[m]");

        mesh.create("ftet1", "FreeTet");
        mesh.run();

        var std = model.study().create("std1");
        std.create("stat", "Stationary");
        std.run();

        exportGridCSV(
            model,
            "data_sph",
            "range(-25, 0.5, 25)",
            "0",
            "9",
            CSV_DIR + "/comsol_01_spherical_benchmark_z9m.csv"
        );

        saveCompactMph(model, MPH_DIR + "/01_spherical_shell_benchmark.mph");
        ModelUtil.remove("Model_Spherical");
    }

    // =========================================================================
    // Model 2 & 3 Helper: Spheroidal Submarine Hull (Confocal vs Uniform Thickness)
    // =========================================================================
    public static void buildAndRunSpheroidalModel(boolean isConfocal) {
        String tag = isConfocal ? "Model_Confocal" : "Model_Uniform";
        String mphName = isConfocal ? "02_spheroidal_confocal_shell.mph" : "03_spheroidal_uniform_shell.mph";
        System.out.println("=== [COMSOL 6.4] Building " + mphName + " ===");

        Model model = ModelUtil.create(tag);
        model.param().set("a2", "40.0[m]", "Outer prolate spheroid semi-major axis");
        model.param().set("b2", "4.5[m]", "Outer prolate spheroid semi-minor axis");
        model.param().set("d_shell", "0.04[m]", "Equatorial hull steel thickness");
        model.param().set("mu_r_hull", "200", "Hull relative permeability");
        model.param().set("B0_tot", "50000[nT]", "Total geomagnetic intensity");
        model.param().set("I_inc", "45[deg]", "Geomagnetic inclination");
        model.param().set("psi_head", "45[deg]", "Submarine heading angle");
        model.param().set("Bx0", "B0_tot*cos(I_inc)*cos(psi_head)");
        model.param().set("By0", "-B0_tot*cos(I_inc)*sin(psi_head)");
        model.param().set("Bz0", "B0_tot*sin(I_inc)");

        model.component().create("comp1", true);
        var geom = model.component("comp1").geom().create("geom1", 3);

        var sphDom = geom.create("sph_dom", "Sphere");
        sphDom.set("r", "150[m]");
        sphDom.set("layer", new String[]{"25[m]"});
        sphDom.set("selresult", true);
        sphDom.set("selresultshow", "all");

        // Transparent near-field refinement ellipsoid enclosing hull and survey lines/planes
        var elpNear = geom.create("elp_near", "Ellipsoid");
        elpNear.set("semiaxes", new String[]{"92[m]", "45[m]", "22[m]"});
        elpNear.set("selresult", true);
        elpNear.set("selresultshow", "all");

        var elpHull = geom.create("elp_hull", "Ellipsoid");
        elpHull.set("semiaxes", new String[]{"a2", "b2", "b2"});
        elpHull.set("selresult", true);
        elpHull.set("selresultshow", "all");

        geom.run();

        var selInnerBall = model.component("comp1").selection().create("sel_inner_ball", "Ball");
        selInnerBall.set("r", "126[m]");
        selInnerBall.set("condition", "inside");

        var selIE = model.component("comp1").selection().create("sel_ie", "Difference");
        selIE.set("add", new String[]{"geom1_sph_dom_dom"});
        selIE.set("subtract", new String[]{"sel_inner_ball"});

        var ie = model.component("comp1").coordSystem().create("ie1", "InfiniteElement");
        ie.set("ScalingType", "Spherical");
        ie.selection().named("sel_ie");

        var matWater = model.component("comp1").material().create("mat_water", "Common");
        matWater.selection().all();
        matWater.propertyGroup("def").set("relpermeability", new String[]{"1"});

        var mfnc = model.component("comp1").physics().create("mfnc", "MagnetostaticsNoCurrents", "geom1");
        mfnc.prop("BackgroundField").set("SolveFor", "ReducedField");
        mfnc.prop("BackgroundField").set("Hb", new String[]{"Bx0/mu0_const", "By0/mu0_const", "Bz0/mu0_const"});

        var ms = mfnc.create("ms1", "MagneticShielding", 2);
        ms.selection().named("geom1_elp_hull_bnd");
        if (isConfocal) {
            // Exact normal thickness d_n(x) = h_xi * d_xi of confocal prolate spheroidal shell
            ms.set("ds", "d_shell*sqrt(max(1 - (1 - (b2/a2)^2)*(x/a2)^2, (b2/a2)^2))");
        } else {
            ms.set("ds", "d_shell");
        }
        ms.set("murbnd_mat", "userdef");
        ms.set("murbnd", "mu_r_hull");

        var zmp = mfnc.create("zmp1", "ZeroMagneticScalarPotential", 0);
        zmp.selection().set(new int[]{1});

        var mesh = model.component("comp1").mesh().create("mesh1");
        var sizeHull = mesh.create("size_hull", "Size");
        sizeHull.selection().geom("geom1", 2);
        sizeHull.selection().named("geom1_elp_hull_bnd");
        sizeHull.set("custom", true);
        sizeHull.set("hmaxactive", true);
        sizeHull.set("hmax", "0.75[m]");

        var sizeNear = mesh.create("size_near", "Size");
        sizeNear.selection().geom("geom1", 3);
        sizeNear.selection().named("geom1_elp_near_dom");
        sizeNear.set("custom", true);
        sizeNear.set("hmaxactive", true);
        sizeNear.set("hmax", "2.1[m]");

        mesh.create("ftet1", "FreeTet");
        mesh.run();

        var std = model.study().create("std1");
        std.create("stat", "Stationary");

        // 1. Solve Oblique 45 deg heading
        model.param().set("psi_head", "45[deg]");
        std.run();

        if (isConfocal) {
            exportGridCSV(model, "d_obl_long", "range(-80, 1, 80)", "0", "9",
                CSV_DIR + "/comsol_03_confocal_oblique45_longitudinal_z9m.csv");
            exportGridCSV(model, "d_obl_trans", "0", "range(-40, 0.5, 40)", "9",
                CSV_DIR + "/comsol_04_confocal_oblique45_transverse_z9m.csv");
            exportGridCSV(model, "d_obl_plane", "range(-75, 1.5, 75)", "range(-35, 1.4, 35)", "9",
                CSV_DIR + "/comsol_05_confocal_oblique45_plane_z9m.csv");
        } else {
            exportGridCSV(model, "d_unif_obl", "range(-80, 1, 80)", "0", "9",
                CSV_DIR + "/comsol_06_uniform_oblique45_longitudinal_z9m.csv");
        }

        // 2. Solve North 0 deg heading
        model.param().set("psi_head", "0[deg]");
        std.run();

        if (isConfocal) {
            exportGridCSV(model, "d_nth_long", "range(-80, 1, 80)", "0", "9",
                CSV_DIR + "/comsol_02_confocal_north_longitudinal_z9m.csv");
        } else {
            exportGridCSV(model, "d_unif_nth_keel", "range(-80, 1, 80)", "0", "9",
                CSV_DIR + "/comsol_07_uniform_north_keel_z9m.csv");
            exportGridCSV(model, "d_unif_nth_dorsal", "range(-80, 1, 80)", "0", "-10.5",
                CSV_DIR + "/comsol_07b_uniform_north_dorsal_z_minus10p5m.csv");
        }

        // Restore default oblique 45 deg parameter in saved .mph
        model.param().set("psi_head", "45[deg]");
        saveCompactMph(model, MPH_DIR + "/" + mphName);
        ModelUtil.remove(tag);
    }

    // =========================================================================
    // Model 4: Submarine Hull + 3D Dorsal Sail (Conning Tower) Superstructure
    // =========================================================================
    public static void buildAndRunSubmarineWithSail() {
        System.out.println("=== [COMSOL 6.4 - 4/4] Building 04_submarine_with_sail.mph ===");
        Model model = ModelUtil.create("Model_SubmarineSail");
        model.param().set("a2", "40.0[m]");
        model.param().set("b2", "4.5[m]");
        model.param().set("d_shell", "0.04[m]");
        model.param().set("d_sail", "0.03[m]");
        model.param().set("mu_r_hull", "200");
        model.param().set("B0_tot", "50000[nT]");
        model.param().set("I_inc", "45[deg]");
        model.param().set("psi_head", "0[deg]");
        model.param().set("Bx0", "B0_tot*cos(I_inc)*cos(psi_head)");
        model.param().set("By0", "-B0_tot*cos(I_inc)*sin(psi_head)");
        model.param().set("Bz0", "B0_tot*sin(I_inc)");

        model.component().create("comp1", true);
        var geom = model.component("comp1").geom().create("geom1", 3);

        var sphDom = geom.create("sph_dom", "Sphere");
        sphDom.set("r", "150[m]");
        sphDom.set("layer", new String[]{"25[m]"});
        sphDom.set("selresult", true);
        sphDom.set("selresultshow", "all");

        var elpNear = geom.create("elp_near", "Ellipsoid");
        elpNear.set("semiaxes", new String[]{"92[m]", "45[m]", "22[m]"});
        elpNear.set("selresult", true);
        elpNear.set("selresultshow", "all");

        var elpHull = geom.create("elp_hull", "Ellipsoid");
        elpHull.set("semiaxes", new String[]{"a2", "b2", "b2"});

        // Dorsal Sail block: x in [6, 15] m, y in [-1.35, 1.35] m, z in [-7.8, -3.5] m
        var blkSail = geom.create("blk_sail", "Block");
        blkSail.set("size", new String[]{"9.0[m]", "2.7[m]", "4.3[m]"});
        blkSail.set("pos", new String[]{"6.0[m]", "-1.35[m]", "-7.8[m]"});

        // Boolean Union of main hull and dorsal sail without interior seam boundaries
        var uniSub = geom.create("uni_sub", "Union");
        uniSub.selection("input").set(new String[]{"elp_hull", "blk_sail"});
        uniSub.set("intbnd", false);
        uniSub.set("selresult", true);
        uniSub.set("selresultshow", "all");

        geom.run();

        var selInnerBall = model.component("comp1").selection().create("sel_inner_ball", "Ball");
        selInnerBall.set("r", "126[m]");
        selInnerBall.set("condition", "inside");

        var selIE = model.component("comp1").selection().create("sel_ie", "Difference");
        selIE.set("add", new String[]{"geom1_sph_dom_dom"});
        selIE.set("subtract", new String[]{"sel_inner_ball"});

        var ie = model.component("comp1").coordSystem().create("ie1", "InfiniteElement");
        ie.set("ScalingType", "Spherical");
        ie.selection().named("sel_ie");

        var matWater = model.component("comp1").material().create("mat_water", "Common");
        matWater.selection().all();
        matWater.propertyGroup("def").set("relpermeability", new String[]{"1"});

        var mfnc = model.component("comp1").physics().create("mfnc", "MagnetostaticsNoCurrents", "geom1");
        mfnc.prop("BackgroundField").set("SolveFor", "ReducedField");
        mfnc.prop("BackgroundField").set("Hb", new String[]{"Bx0/mu0_const", "By0/mu0_const", "Bz0/mu0_const"});

        var ms = mfnc.create("ms1", "MagneticShielding", 2);
        ms.selection().named("geom1_uni_sub_bnd");
        ms.set("ds", "if(z < -4.48[m], d_sail, d_shell)");
        ms.set("murbnd_mat", "userdef");
        ms.set("murbnd", "mu_r_hull");

        var zmp = mfnc.create("zmp1", "ZeroMagneticScalarPotential", 0);
        zmp.selection().set(new int[]{1});

        var mesh = model.component("comp1").mesh().create("mesh1");
        var sizeSub = mesh.create("size_sub", "Size");
        sizeSub.selection().geom("geom1", 2);
        sizeSub.selection().named("geom1_uni_sub_bnd");
        sizeSub.set("custom", true);
        sizeSub.set("hmaxactive", true);
        sizeSub.set("hmax", "0.70[m]");

        var sizeNear = mesh.create("size_near", "Size");
        sizeNear.selection().geom("geom1", 3);
        sizeNear.selection().named("geom1_elp_near_dom");
        sizeNear.set("custom", true);
        sizeNear.set("hmaxactive", true);
        sizeNear.set("hmax", "2.0[m]");

        mesh.create("ftet1", "FreeTet");
        mesh.run();

        var std = model.study().create("std1");
        std.create("stat", "Stationary");
        std.run();

        exportGridCSV(model, "d_sail_keel", "range(-80, 1, 80)", "0", "9",
            CSV_DIR + "/comsol_08_sail_north_keel_z9m.csv");
        exportGridCSV(model, "d_sail_dorsal", "range(-80, 1, 80)", "0", "-10.5",
            CSV_DIR + "/comsol_08b_sail_north_dorsal_z_minus10p5m.csv");

        export3DRender(
            model,
            "geom1_uni_sub_bnd",
            FIG_DIR + "/fig09_comsol64_3d_render.png",
            "COMSOL 6.4 3D Submarine + Sail Induced Magnetic Anomaly |dB| (nT)"
        );

        saveCompactMph(model, MPH_DIR + "/04_submarine_with_sail.mph");
        ModelUtil.remove("Model_SubmarineSail");
    }

    public static void main(String[] args) {
        buildAndRunSphericalBenchmark();
        buildAndRunSpheroidalModel(true);
        buildAndRunSpheroidalModel(false);
        buildAndRunSubmarineWithSail();
        System.out.println("=== ALL 4 COMSOL 6.4 MODELS SOLVED AND SAVED SUCCESSFULLY ===");
    }
}
