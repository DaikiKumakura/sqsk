// Generates ExaLogLog parity vectors by running the reference implementation
// of the ExaLogLog paper (github.com/dynatrace-research/exaloglog-paper) as a
// black box. The reference code is NOT part of SQSK and is not redistributed:
// its license permits internal, non-production use only. This harness is
// SQSK's own code; see scripts/reference/gen_exaloglog_vectors.sh.
import com.dynatrace.exaloglogpaper.ExaLogLog;
import java.util.HexFormat;

public class ExaLogLogVectors {
  static long state;

  static long next() { // SplitMix64, identical to sqsk_hash::SplitMix64
    state += 0x9e3779b97f4a7c15L;
    long z = state;
    z = (z ^ (z >>> 30)) * 0xbf58476d1ce4e5b9L;
    z = (z ^ (z >>> 27)) * 0x94d049bb133111ebL;
    return z ^ (z >>> 31);
  }

  static long hash() { // one in eight hashes is skewed to exercise large update values
    long h = next();
    long r = next();
    return Long.remainderUnsigned(r, 8) == 0 ? h >>> (int) Long.remainderUnsigned(r >>> 3, 64) : h;
  }

  static String num(double v) { // JSON has no infinity literal
    return Double.isInfinite(v) ? "\"inf\"" : Double.toString(v);
  }

  static ExaLogLog build(int t, int d, int p, long seed, int n) {
    state = seed;
    ExaLogLog s = ExaLogLog.create(t, d, p);
    for (int i = 0; i < n; i++) s.add(hash());
    return s;
  }

  public static void main(String[] args) {
    HexFormat hex = HexFormat.of();
    int[][] configs = {{2, 20, 4}, {2, 20, 8}, {2, 24, 6}, {1, 9, 5}, {0, 0, 4}, {2, 16, 3}, {3, 10, 7}, {0, 2, 6}};
    int[] sizes = {0, 1, 7, 100, 3000, 60000};
    StringBuilder out = new StringBuilder("{\"cases\":[\n");
    boolean first = true;
    for (int[] c : configs) {
      for (int n : sizes) {
        long seed = 1000L * c[0] + 100L * c[1] + c[2] + 7L * n;
        ExaLogLog s = build(c[0], c[1], c[2], seed, n);
        if (!first) out.append(",\n");
        first = false;
        out.append(String.format(
            "{\"t\":%d,\"d\":%d,\"p\":%d,\"seed\":\"%s\",\"n\":%d,\"state\":\"%s\",\"estimate\":%s}",
            c[0], c[1], c[2], Long.toUnsignedString(seed), n, hex.formatHex(s.getState()),
            num(s.getDistinctCountEstimate())));
      }
    }
    out.append("\n],\"reductions\":[\n");
    // Downsize (Algorithm 6) and merge of sketches with differing parameters.
    int[][] red = {{2, 24, 10, 20, 6}, {2, 20, 9, 20, 4}, {1, 9, 8, 4, 2}, {2, 16, 7, 0, 3}};
    first = true;
    for (int[] r : red) {
      ExaLogLog a = build(r[0], r[1], r[2], 42, 20000);
      ExaLogLog b = build(r[0], r[3], r[4], 43, 5000);
      ExaLogLog down = a.downsize(r[3], r[4]);
      ExaLogLog merged = ExaLogLog.merge(a, b);
      if (!first) out.append(",\n");
      first = false;
      out.append(String.format(
          "{\"t\":%d,\"d\":%d,\"p\":%d,\"d2\":%d,\"p2\":%d,\"downsized\":\"%s\",\"merged\":\"%s\",\"merged_estimate\":%s}",
          r[0], r[1], r[2], r[3], r[4], hex.formatHex(down.getState()), hex.formatHex(merged.getState()),
          num(merged.getDistinctCountEstimate())));
    }
    out.append("\n]}");
    System.out.println(out);
  }
}
