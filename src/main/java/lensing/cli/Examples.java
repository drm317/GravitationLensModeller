package lensing.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

/** Reproduce the four archived simulations in a separate directory. */
public final class Examples {
    public static void main(String[] args) throws IOException {
        if (args.length > 1) throw new IllegalArgumentException("Usage: Examples [directory]");
        Path directory = Files.createDirectories(Path.of(args.length == 0 ? "examples/generated" : args[0]));
        simulate(directory, "quad");
        simulate(directory, "ring", "0", "0", ".05", "1", "1", "0", "0", "4");
        simulate(directory, "shear", ".09", ".04", ".045", "1", ".7", ".08", ".04", "4");
        simulate(directory, "double", ".2", "0", ".05", "1", "1", "0", "0", "4");
    }

    private static void simulate(Path directory, String name, String... parameters) {
        var args = new ArrayList<>(List.of(parameters));
        args.addAll(List.of("--prefix", directory.resolve(name).toString()));
        if (!name.equals("ring"))
            args.addAll(List.of("--time-delay-distance", "1000", "--fermat-grid", "200"));
        Main.main(args.toArray(String[]::new));
    }
}
