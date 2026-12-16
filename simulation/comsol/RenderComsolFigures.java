/*
 * RenderComsolFigures.java
 *
 * COMSOL Multiphysics 6.4 batch helper for the 3D interface screenshots used in
 * the paper (figure 3): solves the two cleared .mph models, creates a 3D surface
 * plot group of the induced field magnitude |dB| on the hull boundary, sets a
 * side view (z axis downward), and saves the solved models locally.
 *
 * Usage:
 *   1. Put 02_spheroidal_confocal_shell.mph and 04_submarine_with_sail.mph in C:/comsol_work/
 *   2. comsolcompile RenderComsolFigures.java
 *   3. comsolbatch -inputfile RenderComsolFigures.class
 *   4. Open solved02.mph / solved04.mph in COMSOL Desktop, select the plot group
 *      "Confocal Shell |dB|" / "Submarine Sail |dB|" and take the screenshot.
 *
 * The solved files are large (150-175 MB) and must NOT be committed.
 */

import com.comsol.model.*;
import com.comsol.model.util.*;

public class RenderComsolFigures {
    static final String DIR = "C:/comsol_work/";

    public static void main(String[] args) throws Exception {
        String dB = "sqrt((mfnc.Bx-Bx0)^2 + (mfnc.By-By0)^2 + (mfnc.Bz-Bz0)^2)/1[nT]";

        // 02: confocal spheroidal shell, psi = 45 deg
        Model m2 = ModelUtil.load("M02", DIR + "02_spheroidal_confocal_shell.mph");
        m2.study("std1").run();
        var pg2 = m2.result().create("pgdB", "PlotGroup3D");
        pg2.label("Confocal Shell |dB|");
        pg2.set("edges", false);
        pg2.set("showlegends", true);
        var s2 = pg2.create("surf1", "Surface");
        int[] e2 = m2.component("comp1").selection("geom1_elp_hull_bnd").entities();
        s2.create("sel1", "Selection");
        s2.feature("sel1").selection().set(e2);
        s2.set("expr", dB);
        s2.set("colortable", "RainbowLight");
        m2.component("comp1").view().create("view9", "geom1");
        m2.component("comp1").view("view9").camera().set("position", new double[]{35, -140, -30});
        m2.component("comp1").view("view9").camera().set("up", new double[]{0, 0, -1});
        pg2.set("view", "view9");
        pg2.run();
        m2.save(DIR + "solved02.mph");
        System.out.println("SAVED solved02");
        ModelUtil.remove("M02");

        // 04: submarine hull + sail, psi = 0 deg
        Model m4 = ModelUtil.load("M04", DIR + "04_submarine_with_sail.mph");
        m4.study("std1").run();
        var pg4 = m4.result().create("pgdB", "PlotGroup3D");
        pg4.label("Submarine Sail |dB|");
        pg4.set("edges", false);
        pg4.set("showlegends", true);
        var s4 = pg4.create("surf1", "Surface");
        int[] e4 = m4.component("comp1").selection("geom1_uni_sub_bnd").entities();
        s4.create("sel1", "Selection");
        s4.feature("sel1").selection().set(e4);
        s4.set("expr", dB);
        s4.set("colortable", "RainbowLight");
        m4.component("comp1").view().create("view9", "geom1");
        m4.component("comp1").view("view9").camera().set("position", new double[]{35, -140, -30});
        m4.component("comp1").view("view9").camera().set("up", new double[]{0, 0, -1});
        pg4.set("view", "view9");
        pg4.run();
        m4.save(DIR + "solved04.mph");
        System.out.println("SAVED solved04");
        ModelUtil.remove("M04");
    }
}
