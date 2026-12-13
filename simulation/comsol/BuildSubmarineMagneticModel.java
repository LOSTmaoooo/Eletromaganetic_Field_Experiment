/*
 * BuildSubmarineMagneticModel.java
 *
 * Verified COMSOL Multiphysics 6.4 (AC/DC Module) 3D Model Generator for Topic 6:
 * "Submarine Spatial Magnetic Field Distribution Research Based on Spheroidal Shell & FEM"
 *
 * Usage with COMSOL Multiphysics 6.4:
 *   1. Compile:  comsolcompile BuildSubmarineMagneticModel.java
 *   2. Batch:    comsolbatch -inputfile BuildSubmarineMagneticModel.class -outputfile submarine_baseline.mph
 *   Or open `01_spherical_shell_benchmark.mph` .. `04_submarine_with_sail.mph` directly in COMSOL GUI!
 */

import com.comsol.model.*;
import com.comsol.model.util.*;

public class BuildSubmarineMagneticModel {

    public static Model run() {
        Model model = ModelUtil.create("Model");
        model.label("Submarine_Spheroidal_Shell_Magnetic_Field.mph");

        // 1. Global Parameters (synchronized with configs/default_params.yaml)
        model.param().set("a2", "40.0[m]", "Outer prolate spheroid semi-major axis");
        model.param().set("b2", "4.5[m]", "Outer prolate spheroid semi-minor axis");
        model.param().set("d_shell", "0.04[m]", "Equatorial hull steel thickness");
        model.param().set("mu_r_hull", "200", "Relative permeability of ferromagnetic hull");
        model.param().set("B0_tot", "50000[nT]", "Total geomagnetic field intensity");
        model.param().set("I_inc", "45[deg]", "Geomagnetic inclination angle");
        model.param().set("psi_head", "45[deg]", "Submarine heading angle (0=North, 90=East)");

        model.param().set("Bx0", "B0_tot*cos(I_inc)*cos(psi_head)", "Ship-frame longitudinal background B");
        model.param().set("By0", "-B0_tot*cos(I_inc)*sin(psi_head)", "Ship-frame transverse background B");
        model.param().set("Bz0", "B0_tot*sin(I_inc)", "Ship-frame vertical downward background B");

        // 2. 3D Component & Geometry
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
        elpHull.set("selresult", true);
        elpHull.set("selresultshow", "all");

        geom.run();

        // 3. Named Selections & Spherical Infinite Element Domain (125..150 m)
        var selInner = model.component("comp1").selection().create("sel_inner_ball", "Ball");
        selInner.set("r", "126[m]");
        selInner.set("condition", "inside");

        var selIE = model.component("comp1").selection().create("sel_ie", "Difference");
        selIE.set("add", new String[]{"geom1_sph_dom_dom"});
        selIE.set("subtract", new String[]{"sel_inner_ball"});

        var ie = model.component("comp1").coordSystem().create("ie1", "InfiniteElement");
        ie.set("ScalingType", "Spherical");
        ie.selection().named("sel_ie");

        // 4. Seawater / Air Material (mu_r = 1)
        var matWater = model.component("comp1").material().create("mat_water", "Common");
        matWater.selection().all();
        matWater.propertyGroup("def").set("relpermeability", new String[]{"1"});

        // 5. Physics: Magnetic Fields, No Currents (mfnc) with Reduced Field formulation
        var mfnc = model.component("comp1").physics().create("mfnc", "MagnetostaticsNoCurrents", "geom1");
        mfnc.prop("BackgroundField").set("SolveFor", "ReducedField");
        mfnc.prop("BackgroundField").set(
            "Hb", new String[]{"Bx0/mu0_const", "By0/mu0_const", "Bz0/mu0_const"}
        );

        var ms = mfnc.create("ms1", "MagneticShielding", 2);
        ms.selection().named("geom1_elp_hull_bnd");
        ms.set("ds", "d_shell");
        ms.set("murbnd_mat", "userdef");
        ms.set("murbnd", "mu_r_hull");

        var zmp = mfnc.create("zmp1", "ZeroMagneticScalarPotential", 0);
        zmp.selection().set(new int[]{1});

        // 6. Near-Field Refined Tetrahedral Mesh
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

        // 7. Stationary Study
        var std = model.study().create("std1");
        std.create("stat", "Stationary");

        return model;
    }

    public static void main(String[] args) {
        run();
    }
}
