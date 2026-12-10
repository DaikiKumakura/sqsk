// SpaceSaving parity vectors from stream-lib's StreamSummary (Metwally et al. 2005).
// Items are longs (SQSK element hashes). Prints JSON: for each case, the update
// stream and the full counter list in topK order (count, error).
import com.clearspring.analytics.stream.Counter;
import com.clearspring.analytics.stream.StreamSummary;
import java.util.List;
import java.util.SplittableRandom;

public class SpaceSavingVectors {
  static long[][] stream(long seed, int n, int universe, int maxWeight) {
    SplittableRandom r = new SplittableRandom(seed);
    long[] items = new long[universe];
    for (int i = 0; i < universe; i++) items[i] = r.nextLong();
    double[] cum = new double[universe];
    double s = 0;
    for (int k = 0; k < universe; k++) { s += 1.0 / (k + 1); cum[k] = s; }
    long[][] ups = new long[n][2];
    for (int i = 0; i < n; i++) {
      double u = r.nextDouble() * s;
      int lo = 0, hi = universe - 1;
      while (lo < hi) { int mid = (lo + hi) >>> 1; if (cum[mid] < u) lo = mid + 1; else hi = mid; }
      ups[i][0] = items[lo];
      ups[i][1] = 1 + r.nextInt(maxWeight);
    }
    return ups;
  }

  public static void main(String[] args) {
    // capacity, stream length, universe, max weight
    int[][] cfg = {{1, 20, 5, 1}, {2, 200, 20, 1}, {10, 2000, 100, 1}, {10, 2000, 100, 5},
                   {100, 8000, 3000, 3}, {1000, 15000, 2000, 2}, {64, 8000, 8000, 1}};
    StringBuilder out = new StringBuilder("{\"cases\":[");
    for (int c = 0; c < cfg.length; c++) {
      long[][] u = stream(c + 1, cfg[c][1], cfg[c][2], cfg[c][3]);
      StreamSummary<Long> s = new StreamSummary<>(cfg[c][0]);
      for (long[] p : u) s.offer(p[0], (int) p[1]);
      if (c > 0) out.append(',');
      out.append("{\"capacity\":").append(cfg[c][0]).append(",\"updates\":[");
      for (int i = 0; i < u.length; i++) {
        if (i > 0) out.append(',');
        out.append("[\"").append(Long.toUnsignedString(u[i][0])).append("\",").append(u[i][1]).append(']');
      }
      out.append("],\"counters\":[");
      List<Counter<Long>> top = s.topK(cfg[c][0]);
      for (int i = 0; i < top.size(); i++) {
        Counter<Long> x = top.get(i);
        if (i > 0) out.append(',');
        out.append("[\"").append(Long.toUnsignedString(x.getItem())).append("\",").append(x.getCount()).append(',')
            .append(x.getError()).append(']');
      }
      out.append("]}");
    }
    System.out.println(out.append("]}"));
  }
}
