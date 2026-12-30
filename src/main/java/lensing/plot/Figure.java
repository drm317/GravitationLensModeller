package lensing.plot;

import lensing.physics.Vec2;

import java.awt.*;
import java.awt.geom.Path2D;
import java.awt.image.BufferedImage;
import java.io.IOException;
import java.nio.file.Path;
import java.util.List;
import java.util.function.Function;
import javax.imageio.ImageIO;

import static java.lang.Math.*;
import lensing.plot.PlotData.Row;

/** Shared four-panel canvas. Each panel uses its own square coordinate system. */
final class Figure implements AutoCloseable {
    static final Color INK = new Color(0x17283d), BLUE = new Color(0x166a93), PINK = new Color(0xaf3670),
            ORANGE = new Color(0xd56b24), CYAN = new Color(0x5bd4ee), GREY = new Color(0x778698);
    static final int SIZE = 510;
    private final BufferedImage page = new BufferedImage(1500, 1500, BufferedImage.TYPE_INT_RGB);
    private final Graphics2D g = page.createGraphics();

    Figure(String title) {
        g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
        g.setColor(new Color(0xf1f5fa));
        g.fillRect(0, 0, 1500, 1500);
        text(title, 50, 63, 36, INK);
    }

    void text(String value, int x, int y, int size, Color colour) {
        g.setFont(new Font(Font.SANS_SERIF, size >= 23 ? Font.BOLD : Font.PLAIN, size));
        g.setColor(colour);
        g.drawString(value, x, y);
    }

    void bar(int x, int y, int width, int height, Color colour) {
        g.setColor(colour);
        g.fillRect(x, y, width, height);
    }

    void panel(int index, String title, String caption) {
        g.setClip(null);
        g.setTransform(base);
        g.translate(138 + 730 * (index % 2), 180 + 700 * (index / 2));
        bar(-98, -80, 690, 680, Color.WHITE);
        text(title, -68, -34, 25, INK);
        text(caption, -68, 572, 18, INK);
    }

    private final java.awt.geom.AffineTransform base = g.getTransform();

    void marker(int x, int y, Color colour, String label, boolean dark, String type) {
        Shape shape = switch (type) {
            case "saddle" -> new Polygon(new int[]{x, x+10, x, x-10}, new int[]{y-10, y, y+10, y}, 4);
            case "maximum" -> new Rectangle(x-8, y-8, 16, 16);
            default -> new java.awt.geom.Ellipse2D.Double(x-8, y-8, 16, 16);
        };
        g.setStroke(new BasicStroke(2));
        if (type.equals("cross") || type.equals("critical")) {
            g.setColor(colour);
            g.drawLine(x-10, y, x+10, y);
            g.drawLine(x, y-10, x, y+10);
        } else {
            if (!type.equals("outline")) {
                g.setColor(colour);
                g.fill(shape);
            }
            g.setColor(type.equals("outline") ? colour : INK);
            g.draw(shape);
        }
        text(label, x + 12, y - 9, 20, dark ? Color.WHITE : INK);
    }

    class Plane {
        private final Vec2 centre;
        private final double scale;
        private final int sign;

        Plane(Vec2 centre, double radius, boolean sky, String axis) {
            this.centre = centre;
            scale = SIZE / (2 * radius);
            sign = sky ? -1 : 1;
            for (int i = 0; i <= 4; i++) {
                int offset = SIZE * i / 4;
                double delta = radius * (i / 2.0 - 1);
                Color grid = new Color(0xdde5ef);
                bar(offset, 0, 1, SIZE, grid);
                bar(0, offset, SIZE, 1, grid);
                text("%.3g".formatted(centre.x() + sign * delta), offset - 20, SIZE + 24, 16, INK);
                text("%.3g".formatted(centre.y() - delta), -78, offset + 6, 16, INK);
            }
            text(axis, 0, -8, 16, GREY);
            g.clipRect(0, 0, SIZE, SIZE);
        }

        int x(Vec2 p) { return (int) round(SIZE / 2.0 + sign * (p.x() - centre.x()) * scale); }
        int y(Vec2 p) { return (int) round(SIZE / 2.0 - (p.y() - centre.y()) * scale); }

        void raster(BufferedImage image) { g.drawImage(image, 0, 0, SIZE, SIZE, null); }

        void line(List<Row> rows, Function<Row, Vec2> coordinates, Color colour, boolean dashed) {
            if (rows.isEmpty()) return;
            var path = new Path2D.Double();
            Vec2 start = coordinates.apply(rows.getFirst());
            path.moveTo(x(start), y(start));
            for (Row row : rows) {
                Vec2 p = coordinates.apply(row);
                path.lineTo(x(p), y(p));
            }
            g.setColor(colour);
            g.setStroke(dashed ? new BasicStroke(2, 0, 0, 10, new float[]{8, 6}, 0) : new BasicStroke(3));
            g.draw(path);
            if (path.getBounds().isEmpty()) g.fillOval(x(start)-4, y(start)-4, 8, 8);
        }

        void mark(Vec2 p, Color colour, String label, boolean dark, String type) {
            marker(x(p), y(p), colour, label, dark, type);
        }

        void source(Vec2 p, double sigma) {
            for (int k = 2; k >= 1; k--) {
                int r = (int) round(scale * k * sigma);
                g.setColor(new Color(220, 110, 30, 45));
                g.fillOval(x(p)-r, y(p)-r, 2*r, 2*r);
                g.setColor(ORANGE);
                g.setStroke(new BasicStroke(2));
                g.drawOval(x(p)-r, y(p)-r, 2*r, 2*r);
            }
            mark(p, ORANGE, "", false, "cross");
        }
    }

    void save(String path) throws IOException {
        try (var out = java.nio.file.Files.newOutputStream(Path.of(path))) {
            ImageIO.write(page, "png", out);
        }
        System.out.println(path);
    }

    @Override public void close() { g.dispose(); }
}
