package lensing.plot;

import lensing.physics.Vec2;

import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

import static java.lang.Math.*;

/** Readers for the simulator's flat metadata, numeric tables and binary Netpbm rasters. */
public record PlotData(String prefix) {
    public record Row(Map<String, String> values) {
        public String text(String key) {
            String value = values.get(key);
            if (value == null) throw new IllegalArgumentException("Missing field " + key);
            return value;
        }
        public double number(String key) { return Double.parseDouble(text(key)); }
        Vec2 pair(String x, String y) { return new Vec2(number(x), number(y)); }
        Vec2 sky(String name) { return pair(name + "_east_arcsec", name + "_north_arcsec").scale(1000); }
    }

    public Row config() throws IOException {
        String json = Files.readString(Path.of(prefix + "_config.json"));
        var fields = new HashMap<String, String>();
        var matches = Pattern.compile("\"(\\w+)\"\\s*:\\s*\"?([^,\\s}\"]+)").matcher(json);
        while (matches.find()) fields.put(matches.group(1), matches.group(2));
        return new Row(fields);
    }

    public List<Row> rows(String suffix) throws IOException {
        try (var file = Files.newBufferedReader(Path.of(prefix + suffix + ".csv"))) {
            String[] keys = file.readLine().split(",");
            return file.lines().map(line -> {
                String[] values = line.split(",", -1);
                var row = new HashMap<String, String>();
                for (int i = 0; i < keys.length; i++) row.put(keys[i], values[i]);
                return new Row(row);
            }).toList();
        }
    }

    private static final int[] BRIGHTNESS = {0x050416, 0x40116b, 0x962c80, 0xe95064, 0xfea66f, 0xfcfdbf};
    private static final int[] POTENTIAL = {0x440154, 0x414487, 0x2a788e, 0x22a884, 0x7ad151, 0xfde725};

    private static int colour(int[] palette, double value) {
        double index = clamp(value, 0, 1) * (palette.length - 1);
        int i = min((int) index, palette.length - 2);
        double weight = index - i;
        int rgb = 0;
        for (int shift = 0; shift <= 16; shift += 8) {
            int a = (palette[i] >> shift) & 255, b = (palette[i + 1] >> shift) & 255;
            rgb |= (int) round(a + weight * (b - a)) << shift;
        }
        return rgb;
    }

    private static String line(DataInputStream in) throws IOException {
        var result = new StringBuilder();
        int c;
        while ((c = in.readUnsignedByte()) != '\n') result.append((char) c);
        return result.toString().trim();
    }

    BufferedImage raster(boolean parity) throws IOException {
        Path path = Path.of(prefix + (parity ? "_parity.ppm" : ".pgm"));
        try (var in = new DataInputStream(new BufferedInputStream(Files.newInputStream(path)))) {
            if (!line(in).equals(parity ? "P6" : "P5")) throw new IOException("Unexpected format in " + path);
            String[] dimensions = line(in).split("\\s+");
            int n = Integer.parseInt(dimensions[0]);
            if (n != Integer.parseInt(dimensions[1]) || !line(in).equals(parity ? "255" : "65535"))
                throw new IOException("Unexpected raster dimensions or depth");
            var image = new BufferedImage(n, n, BufferedImage.TYPE_INT_RGB);
            for (int y = 0; y < n; y++) {
                for (int x = 0; x < n; x++) {
                    int rgb = parity ? (in.readUnsignedByte() << 16) | in.readUnsignedShort()
                                     : colour(BRIGHTNESS, in.readUnsignedShort() / 65535.0);
                    image.setRGB(x, y, rgb);
                }
            }
            return image;
        }
    }

    record Surface(BufferedImage image, double low, double high) {}

    Surface surface(int n, List<Row> images) throws IOException {
        if (n < 1 || n > 2048) throw new IOException("Run lens with --fermat-grid N first");
        double[] z = new double[n * n];
        try (var input = Files.newBufferedReader(Path.of(prefix + "_fermat.csv"))) {
            input.readLine();
            for (int i = 0; i < z.length; i++) {
                String line = input.readLine();
                if (line == null) throw new IOException("Incomplete Fermat grid");
                z[i] = Double.parseDouble(line.substring(line.lastIndexOf(',') + 1));
            }
            if (input.readLine() != null) throw new IOException("Unexpected Fermat grid size");
        }
        var stats = Arrays.stream(z).summaryStatistics();
        double low = stats.getMin(), high = stats.getMax();
        // Reference the first arrival, falling back to the sampled minimum for a ring.
        double zero = images.isEmpty() ? low : images.getFirst().number("fermat_arcsec2");
        var image = new BufferedImage(n, n, BufferedImage.TYPE_INT_RGB);
        double step = max(high - low, 1e-12) / 14;
        for (int i = 0; i < z.length; i++) {
            // Trace contour crossings between horizontally and vertically adjacent grid samples.
            double level = (z[i] - low) / step;
            boolean contour = (i >= n && floor(level) != floor((z[i - n] - low) / step))
                    || (i % n > 0 && floor(level) != floor((z[i - 1] - low) / step));
            image.setRGB(i % n, i / n, contour ? 0xc5dede : colour(POTENTIAL, level / 14));
        }
        return new Surface(image, low - zero, high - zero);
    }
}
