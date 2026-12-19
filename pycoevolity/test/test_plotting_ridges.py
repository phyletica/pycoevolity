#! /usr/bin/env python

"""
Tests of the ridge-plot functions: stats.bw_nrd0,
plotting.get_ridge_densities, and plotting.plot_ridges.

These mimic R's stats::bw.nrd0, ggplot2's stat_density, and
ggridges::geom_density_ridges(stat = "density", scale = 8,
rel_min_height = 0.001), as used by the R scripts that pyco-sumtimes and
pyco-sumsizes used to run.

Expected values were computed with R 4.x (not with pycoevolity or the
libraries it uses), with bw.nrd0 and an exact Gaussian kernel density:

    kde <- function(g, x, bw) sapply(g, function(p) mean(dnorm((p - x) / bw)) / bw)

(R's density() uses an FFT approximation; pycoevolity evaluates the kernel
density exactly, so the exact values are the reference.)
"""

import unittest
import logging

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.colors

from pycoevolity import stats
from pycoevolity import plotting
from pycoevolity import errors

_LOG = logging.getLogger(__name__)


class BwNrd0TestCase(unittest.TestCase):

    def test_typical(self):
        # sd = 1.5811, IQR / 1.34 = 1.4925 (smaller)
        self.assertAlmostEqual(
                stats.bw_nrd0([1, 2, 3, 4, 5]),
                0.973584622850636,
                places = 14)

    def test_numpy_array(self):
        self.assertAlmostEqual(
                stats.bw_nrd0(np.array([1.0, 2.0, 3.0, 4.0, 5.0])),
                0.973584622850636,
                places = 14)

    def test_two_values(self):
        self.assertAlmostEqual(
                stats.bw_nrd0([0, 1]),
                0.292349069763624,
                places = 14)
        self.assertAlmostEqual(
                stats.bw_nrd0([2, 4]),
                0.584698139527247,
                places = 14)

    def test_zero_iqr_uses_sd(self):
        self.assertAlmostEqual(
                stats.bw_nrd0([1, 1, 1, 1, 5]),
                1.16687274961879,
                places = 13)

    def test_zero_sd_uses_first_value(self):
        self.assertAlmostEqual(
                stats.bw_nrd0([2, 2, 2]),
                1.44493481116842,
                places = 13)

    def test_all_zero_uses_one(self):
        self.assertAlmostEqual(
                stats.bw_nrd0([0, 0, 0]),
                0.722467405584208,
                places = 14)

    def test_too_few_values(self):
        with self.assertRaises(errors.PycoevolityError):
            stats.bw_nrd0([1.0])
        with self.assertRaises(errors.PycoevolityError):
            stats.bw_nrd0([])


class GetRidgeDensitiesTestCase(unittest.TestCase):

    def test_one_sample(self):
        grid, densities = plotting.get_ridge_densities(
                [[0.0, 1.0]],
                n = 3,
                rel_min_height = 0.0)
        np.testing.assert_allclose(grid, [0.0, 0.5, 1.0])
        self.assertEqual(len(densities), 1)
        np.testing.assert_allclose(
                densities[0],
                [0.684269371184974, 0.316109110334399, 0.684269371184974],
                rtol = 1e-12)

    def test_common_grid_spans_all_samples(self):
        # Each sample gets its own bandwidth, but both are evaluated on one
        # grid spanning the range of all samples combined.
        grid, densities = plotting.get_ridge_densities(
                [[0.0, 1.0], [2.0, 4.0]],
                n = 5,
                rel_min_height = 0.0)
        np.testing.assert_allclose(grid, [0.0, 1.0, 2.0, 3.0, 4.0])
        self.assertEqual(len(densities), 2)
        np.testing.assert_allclose(
                densities[0],
                [6.84269371184974e-01, 6.84269371184974e-01,
                 1.96468539177548e-03, 4.69069247150155e-11,
                 9.28560530832435e-24],
                rtol = 1e-12)
        np.testing.assert_allclose(
                densities[1],
                [0.000982342695887739, 0.079027932832536202,
                 0.342134685592486942, 0.158054555167199601,
                 0.342134685592486942],
                rtol = 1e-12)

    def test_default_number_of_points(self):
        grid, densities = plotting.get_ridge_densities([[0.0, 1.0]])
        self.assertEqual(len(grid), 512)
        self.assertEqual(len(densities[0]), 512)
        self.assertEqual(grid[0], 0.0)
        self.assertEqual(grid[-1], 1.0)

    def test_x_range_widens_grid(self):
        grid, densities = plotting.get_ridge_densities(
                [[1.0, 2.0]],
                n = 7,
                x_range = (0.0, 3.0),
                rel_min_height = 0.0)
        np.testing.assert_allclose(grid, [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0])
        np.testing.assert_allclose(
                densities[0],
                [0.00196468539177548, 0.15805586566507240,
                 0.68426937118497388, 0.31610911033439920,
                 0.68426937118497388, 0.15805586566507240,
                 0.00196468539177548],
                rtol = 1e-12)

    def test_x_range_does_not_narrow_grid(self):
        grid, densities = plotting.get_ridge_densities(
                [[0.0, 1.0]],
                n = 3,
                x_range = (0.4, 0.6),
                rel_min_height = 0.0)
        np.testing.assert_allclose(grid, [0.0, 0.5, 1.0])

    def test_x_range_widens_one_side(self):
        grid, densities = plotting.get_ridge_densities(
                [[1.0, 2.0]],
                n = 3,
                x_range = (0.0, 1.5),
                rel_min_height = 0.0)
        np.testing.assert_allclose(grid, [0.0, 1.0, 2.0])

    def test_rel_min_height_is_relative_to_all_ridges(self):
        # B = 50 * A, so B's peak is 1/50 = 0.02 of A's peak. With a cutoff of
        # 0.5 of the overall maximum, all of B is below the cutoff, even
        # though B's own peak would pass a cutoff computed for B alone.
        a = [0.0, 0.1, 0.2]
        b = [0.0, 5.0, 10.0]
        grid, densities = plotting.get_ridge_densities(
                [a, b],
                n = 101,
                rel_min_height = 0.5)
        self.assertTrue(np.all(np.isnan(densities[1])))
        self.assertAlmostEqual(np.nanmax(densities[0]), 3.3497376061036661,
                places = 12)

        grid, densities = plotting.get_ridge_densities(
                [a, b],
                n = 101,
                rel_min_height = 0.0)
        self.assertFalse(np.any(np.isnan(densities[0])))
        self.assertFalse(np.any(np.isnan(densities[1])))
        self.assertAlmostEqual(np.max(densities[1]), 0.0669947521220733,
                places = 13)

    def test_rel_min_height_trims_tails(self):
        # A's density falls far below 0.001 of its peak at the far end of a
        # grid widened to 10.
        grid, densities = plotting.get_ridge_densities(
                [[0.0, 0.1, 0.2]],
                n = 101,
                x_range = (0.0, 10.0),
                rel_min_height = 0.001)
        d = densities[0]
        self.assertFalse(np.isnan(d[1]))   # x = 0.1, the peak
        self.assertTrue(np.isnan(d[-1]))   # x = 10
        self.assertTrue(np.all(np.isnan(d[20:])))   # x >= 2

    def test_rel_min_height_interior_gap(self):
        # Two clusters, at 0-0.2 and 10-10.2. Relative to its peak, the
        # density dips to 0.687 between them; with a cutoff of 0.8 the grid
        # points 31-71 (of 0-102) are removed, and both clusters are kept.
        c = [0.0, 0.1, 0.2, 10.0, 10.1, 10.2]
        grid, densities = plotting.get_ridge_densities(
                [c],
                n = 103,
                rel_min_height = 0.8)
        d = densities[0]
        expected_nan = np.zeros(103, dtype = bool)
        expected_nan[31:72] = True
        np.testing.assert_array_equal(np.isnan(d), expected_nan)

    def test_samples_need_two_values(self):
        with self.assertRaises(errors.PycoevolityError):
            plotting.get_ridge_densities([[0.0, 1.0], [2.0]])


class PlotRidgesTestCase(unittest.TestCase):

    def setUp(self):
        self.fig, self.ax = plt.subplots()
        # Grid 0-10 with 101 points (spacing 0.1). The peaks of a (at 0.1)
        # and b (at 5) are grid points; b = 50 * a, so b's peak is 0.02 of
        # a's. c's peak is between those.
        self.labels = ["a", "b", "c"]
        self.samples = [
                [0.0, 0.1, 0.2],
                [0.0, 5.0, 10.0],
                [2.0, 4.0],
        ]

    def tearDown(self):
        plt.close(self.fig)

    def plot(self, **kwargs):
        args = dict(
                ax = self.ax,
                labels = self.labels,
                samples = self.samples,
                n = 101)
        args.update(kwargs)
        return plotting.plot_ridges(**args)

    def test_returns_fill_and_line_per_ridge(self):
        ridges = self.plot()
        self.assertEqual(len(ridges), 3)
        for fill, line in ridges:
            self.assertIsInstance(fill, matplotlib.collections.PolyCollection)
            self.assertIsInstance(line, matplotlib.lines.Line2D)

    def test_first_label_at_top(self):
        self.plot()
        ticks = list(self.ax.get_yticks())
        tick_labels = [t.get_text() for t in self.ax.get_yticklabels()]
        self.assertEqual(dict(zip(ticks, tick_labels)),
                {2.0: "a", 1.0: "b", 0.0: "c"})

    def test_tick_labels_sit_on_baselines(self):
        self.plot()
        for t in self.ax.get_yticklabels():
            self.assertEqual(t.get_verticalalignment(), "bottom")

    def test_ridges_start_at_their_baselines(self):
        ridges = self.plot()
        for baseline, (fill, line) in zip([2.0, 1.0, 0.0], ridges):
            y = np.concatenate([p.vertices[:, 1] for p in fill.get_paths()])
            self.assertAlmostEqual(np.min(y), baseline)
            heights = np.asarray(line.get_ydata(), dtype = float) - baseline
            self.assertTrue(np.nanmin(heights) >= 0.0)

    def test_tallest_ridge_is_scale_rows_tall(self):
        ridges = self.plot()
        fill, line = ridges[0]
        self.assertAlmostEqual(np.nanmax(line.get_ydata()), 2.0 + 8.0)

        ridges = self.plot(scale = 3)
        fill, line = ridges[0]
        self.assertAlmostEqual(np.nanmax(line.get_ydata()), 2.0 + 3.0)

    def test_heights_relative_to_tallest_ridge(self):
        ridges = self.plot()
        fill, line = ridges[1]
        # 8 rows * 0.0669947521220733 / 3.3497376061036661 = 8 * 0.02
        self.assertAlmostEqual(np.nanmax(line.get_ydata()), 1.0 + 0.16)

    def test_line_follows_grid(self):
        ridges = self.plot()
        fill, line = ridges[0]
        np.testing.assert_allclose(line.get_xdata(), np.linspace(0, 10, 101))

    def test_tails_trimmed_by_default(self):
        ridges = self.plot()
        fill, line = ridges[0]
        y = np.asarray(line.get_ydata(), dtype = float)
        self.assertTrue(np.isnan(y[-1]))   # a is far below 0.001 at x = 10
        self.assertFalse(np.isnan(y[1]))

    def test_lower_rows_in_front(self):
        ridges = self.plot()
        fill_z = [fill.get_zorder() for fill, line in ridges]
        line_z = [line.get_zorder() for fill, line in ridges]
        self.assertTrue(fill_z[0] < fill_z[1] < fill_z[2])
        self.assertTrue(line_z[0] < line_z[1] < line_z[2])
        # Each ridge's line is in front of its own fill, but behind the
        # next row's fill.
        for i in range(3):
            self.assertTrue(fill_z[i] < line_z[i])
        for i in range(2):
            self.assertTrue(line_z[i] < fill_z[i + 1])

    def test_default_style(self):
        ridges = self.plot()
        for fill, line in ridges:
            np.testing.assert_allclose(fill.get_facecolor()[0],
                    matplotlib.colors.to_rgba("0.7"))
            np.testing.assert_allclose(
                    matplotlib.colors.to_rgba(line.get_color()),
                    matplotlib.colors.to_rgba("black"))
        for spine in self.ax.spines.values():
            self.assertFalse(spine.get_visible())

    def test_colors(self):
        colors = ["red", "#0000ff", "green"]
        ridges = self.plot(colors = colors)
        for color, (fill, line) in zip(colors, ridges):
            np.testing.assert_allclose(fill.get_facecolor()[0],
                    matplotlib.colors.to_rgba(color))

    def test_wrong_number_of_colors(self):
        with self.assertRaises(errors.PycoevolityError):
            self.plot(colors = ["red", "blue"])

    def test_mismatched_labels_and_samples(self):
        with self.assertRaises(errors.PycoevolityError):
            self.plot(labels = ["a", "b"])

    def test_axis_labels(self):
        self.plot(x_label = "Time", y_label = "Comparison")
        self.assertEqual(self.ax.get_xlabel(), "Time")
        self.assertEqual(self.ax.get_ylabel(), "Comparison")

    def test_default_x_limits_pad_five_percent(self):
        self.plot()
        lower, upper = self.ax.get_xlim()
        self.assertAlmostEqual(lower, -0.5)
        self.assertAlmostEqual(upper, 10.5)

    def test_y_limits(self):
        self.plot()
        lower, upper = self.ax.get_ylim()
        self.assertTrue(-0.5 < lower <= 0.0)
        self.assertTrue(upper >= 10.0)
        self.assertTrue(upper < 10.5)

    def test_include_zero(self):
        self.labels = ["d"]
        self.samples = [[2.0, 4.0]]
        self.plot(include_zero = True)
        lower, upper = self.ax.get_xlim()
        self.assertEqual(lower, 0.0)
        self.assertTrue(upper > 4.0)

    def test_include_zero_widens_grid(self):
        self.labels = ["d"]
        self.samples = [[2.0, 4.0]]
        ridges = self.plot(include_zero = True, n = 5)
        fill, line = ridges[0]
        np.testing.assert_allclose(line.get_xdata(), [0.0, 1.0, 2.0, 3.0, 4.0])

    def test_x_limits(self):
        self.plot(x_limits = (8.0, -1.0))
        self.assertEqual(self.ax.get_xlim(), (-1.0, 8.0))

    def test_x_limits_override_include_zero(self):
        self.plot(x_limits = (1.0, 8.0), include_zero = True)
        self.assertEqual(self.ax.get_xlim(), (1.0, 8.0))

    def test_few_x_ticks(self):
        # Sizes span 0.0006-0.0046 (as in pyco-sumsizes); matplotlib's default
        # puts 9 ticks here, and their labels overlap.
        self.labels = ["d"]
        self.samples = [[0.0006, 0.0011, 0.0046]]
        self.plot()
        lower, upper = self.ax.get_xlim()
        ticks = [t for t in self.ax.get_xticks() if lower <= t <= upper]
        self.assertEqual([round(t, 6) for t in ticks],
                [0.001, 0.002, 0.003, 0.004])

        self.ax.clear()
        self.plot(max_x_ticks = 10)
        lower, upper = self.ax.get_xlim()
        ticks = [t for t in self.ax.get_xticks() if lower <= t <= upper]
        self.assertEqual(len(ticks), 9)

    def test_x_limits_do_not_drop_samples(self):
        # d = (-1, 0, 1), peak 0.334973760610367 at 0, and 0.326031200862398
        # at 0.5 (bandwidth from all three values). With x limits of
        # (-0.5, 0.5) the grid still spans the samples (-1 to 1).
        self.labels = ["d"]
        self.samples = [[-1.0, 0.0, 1.0]]
        ridges = self.plot(x_limits = (-0.5, 0.5), n = 201)
        fill, line = ridges[0]
        x = np.asarray(line.get_xdata(), dtype = float)
        y = np.asarray(line.get_ydata(), dtype = float)
        np.testing.assert_allclose(x, np.linspace(-1, 1, 201))
        self.assertAlmostEqual(y[100], 8.0)
        self.assertAlmostEqual(y[150],
                8.0 * 0.326031200862398 / 0.334973760610367,
                places = 12)


if __name__ == '__main__':
    unittest.main()
