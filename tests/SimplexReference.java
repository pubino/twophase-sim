package twophase_animate;

import java.awt.Graphics;
import java.lang.reflect.Field;
import java.util.Random;
import java.util.StringJoiner;

/** Runs the original solver with a reproducible random seed and no display. */
public final class SimplexReference extends SimplexCanvas {
    private int iteration;

    SimplexReference() {
        super(new Simplex() {
            @Override void appendOutput(String text) {}
        });
    }

    @Override
    boolean refactor(int m, int[] ka, int[] ia, double[] a, int[] basics, int out, boolean v) {
        boolean refactored = super.refactor(m, ka, ia, a, basics, out, v);
        StringJoiner row = new StringJoiner(",");
        row.add("BASIS").add(Integer.toString(++iteration)).add(Boolean.toString(refactored));
        for (int variable : basics) row.add(Integer.toString(variable));
        System.out.println(row);
        return refactored;
    }

    @Override
    public void paint(Graphics g) {
        if (paint_flag != 2) return;
        StringJoiner row = new StringJoiner(",");
        row.add("FRAME").add(Integer.toString(iteration)).add(Double.toString(objval))
            .add(Double.toString(0.0));
        for (int i = 0; i < n; i++) row.add(Double.toString(force[i]));
        System.out.println(row);
    }

    public static void main(String[] args) throws ReflectiveOperationException {
        Field source = Class.forName("java.lang.Math$RandomNumberGeneratorHolder")
            .getDeclaredField("randomNumberGenerator");
        source.setAccessible(true);
        ((Random) source.get(null)).setSeed(Long.parseLong(args[1]));

        SimplexReference model = new SimplexReference();
        model.animate_freq = "Every Iteration";
        model.genprob(10, args[0] + ".data");
        if (args.length == 3 && args[2].equals("uplift")) {
            for (int row = 0; row < model.rhs.length; row++) model.rhs[row] *= -1.0;
        }
        Field animate = SimplexCanvas.class.getDeclaredField("animate");
        animate.setAccessible(true);
        animate.set(model, Thread.currentThread());
        model.run();
        System.out.println("FINAL," + model.wt);
    }
}
