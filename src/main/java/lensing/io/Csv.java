package lensing.io;

import lensing.physics.Vec2;

import java.io.*;
import java.nio.file.*;
import java.util.function.ToDoubleFunction;

/** Numeric output tables with fixed, comma-free labels. */
public final class Csv implements Closeable {
    private final BufferedWriter writer;

    public Csv(String path, String header) throws IOException {
        writer = Files.newBufferedWriter(Path.of(path));
        writer.write(header);
        writer.newLine();
    }

    public void row(Object... values) throws IOException {
        for (int i = 0; i < values.length; i++) {
            if (i > 0) writer.write(',');
            writer.write(values[i].toString());
        }
        writer.newLine();
    }

    @Override public void close() throws IOException { writer.close(); }

    public static void surface(String path, String axes, int n, double width, Vec2 centre,
                        ToDoubleFunction<Vec2> potential) throws IOException {
        try (var file = new Csv(path, axes + ",fermat_arcsec2")) {
            // Sample the potential at pixel centres in the requested coordinate frame.
            for (int j = 0; j < n; j++) {
                for (int i = 0; i < n; i++) {
                    Vec2 t = centre.plus(new Vec2((i + .5 - n * .5) * width / n,
                                                  (n * .5 - j - .5) * width / n));
                    file.row(t.x(), t.y(), potential.applyAsDouble(t));
                }
            }
        }
    }
}
