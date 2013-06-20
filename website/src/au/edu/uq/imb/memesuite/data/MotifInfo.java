package au.edu.uq.imb.memesuite.data;

public interface MotifInfo {
  Alphabet getAlphabet();
  int getMotifCount();
  int getTotalCols();
  int getMinCols();
  int getMaxCols();
  double getAverageCols();
  double getStandardDeviationCols();
}
