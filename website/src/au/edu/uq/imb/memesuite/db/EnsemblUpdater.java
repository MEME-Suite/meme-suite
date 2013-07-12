package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.data.Alphabet;
import org.apache.commons.net.ftp.FTPClient;
import org.apache.commons.net.ftp.FTPFile;
import org.apache.commons.net.ftp.FTPFileFilter;
import org.jsoup.Jsoup;
import org.jsoup.nodes.Document;
import org.jsoup.nodes.Element;
import org.jsoup.select.Elements;
import org.sqlite.SQLiteDataSource;

import java.io.File;
import java.io.FileFilter;
import java.io.IOException;
import java.net.URL;
import java.util.ArrayList;
import java.util.Iterator;
import java.util.List;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * TODO input description
 */
public class EnsemblUpdater extends SequenceUpdater {
  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.updatedb.ensembl");
  private static Pattern dnaFilePattern = Pattern.compile("^.*\\.dna\\.toplevel\\.fa\\.gz$");
  private static Pattern aaFilePattern = Pattern.compile("^.*\\.pep\\.all\\.fa\\.gz$");
  private static Pattern abinitioFilePattern = Pattern.compile("^.*\\.pep\\.abinitio\\.fa\\.gz$");
  private static Pattern releasePattern = Pattern.compile("/release-(\\d+)/");
  private static final String HOST = "ftp.ensembl.org";
  private static final String GENOMES = "ENSEMBL Genomes";
  private static final String AB_INITIO = "ENSEMBL Ab Initio Predicted Proteins";
  private static final int ENSEMBL_RETRIEVER_ID = 2;

  public EnsemblUpdater(SQLiteDataSource dataSource, File binDir, File dbDir) {
    super(dataSource, binDir, dbDir);
  }

  protected List<EnsemblGenome> scrapeAvailableGenomes() {
    List<EnsemblGenome> genomes = new ArrayList<EnsemblGenome>();
    // get a listing of species
    try {
      Document doc = Jsoup.connect("http://www.ensembl.org/info/data/ftp/index.html").get();
      Elements rows = doc.select("table.data_table tbody tr");
      for (int i = 0; i < rows.size(); i++) {
        Element row = rows.get(i);
        Elements rowItems = row.select("td");
        String commonName = rowItems.get(1).select("b").get(0).text();
        String scientificName = rowItems.get(1).select("i").get(0).text();
        String dnaPath = new URL(rowItems.get(2).select("a").attr("href")).getPath();
        String proteinPath = new URL(rowItems.get(5).select("a").attr("href")).getPath();
        genomes.add(new EnsemblGenome(GENOMES, commonName, scientificName, Alphabet.DNA, dnaPath, dnaFilePattern));
        genomes.add(new EnsemblGenome(GENOMES, commonName, scientificName, Alphabet.PROTEIN, proteinPath, aaFilePattern));
        genomes.add(new EnsemblGenome(AB_INITIO, commonName, scientificName, Alphabet.PROTEIN, proteinPath, abinitioFilePattern));
      }
    } catch (IOException e) {
      logger.log(Level.SEVERE, "Unable to get species listing");
    }
    return genomes;
  }

  protected boolean determineFtpSource(FTPClient ftp, EnsemblGenome genome) throws IOException {
    FTPFileFilter filter = new SequenceFileFilter(genome.getFilePattern());
    logger.log(Level.INFO, "Looking for " + genome.getSequenceVersion() + " sequences at " + genome.getRemoteDir());
    FTPFile[] files = ftp.mlistDir(genome.getRemoteDir(), filter);
    if (files.length == 0) {
      logger.log(Level.WARNING, "Skipping " + genome.getSequenceVersion() + " as no sequence found.");
      return false;
    }
    FTPFile sequenceFile;
    if (files.length == 1) {
      sequenceFile = files[0];
    } else {
      throw new IOException("Too many files match the pattern");
    }
    logger.log(Level.INFO, "Using file " + sequenceFile.getName() + " for " +
        genome.getListingName() + " " + genome.getSequenceVersion());
    genome.setRemoteInfo(sequenceFile.getName(), sequenceFile.getSize());
    return true;
  }

  @Override
  public void run() {
    try {
      List<EnsemblGenome> genomes = scrapeAvailableGenomes();
      if (genomes.isEmpty()) {
        logger.log(Level.SEVERE, "Failed parsing the genome releases from the FAQ... No genomes found!");
        return;
      }
      // query the database to see which genomes we already have
      // and remove them so we don't download them again
      Iterator<EnsemblGenome> iterator = genomes.iterator();
      while (iterator.hasNext()) {
        EnsemblGenome genome = iterator.next();
        if (sourceExists(genome)) {
          iterator.remove();
          logger.log(Level.INFO, "Already have " + genome.generateLocalName());
        }
      }
      if (genomes.isEmpty()) return;

      FTPClient ftp = new FTPClient();
      if (!loginFtp(ftp, HOST)) return;

      ftp.logout();
      ftp.disconnect();
    } catch (Exception e) {
      logger.log(Level.SEVERE, "Abandoning Update!", e);

    }
  }

  private static class EnsemblGenome extends FtpSource {
    private String categoryName;
    private String commonName;
    private String scientificName;
    private Alphabet alphabet;
    private String ftpDir;
    private String ftpName;
    private long ftpSize;
    private Pattern filePattern;
    // derived from ftpDir
    private String version;
    private int edition;
    // files
    private File packedFile;
    private File sequenceFile;
    private File bgFile;
    // stats
    private long seqCount;
    private long seqMinLen;
    private long seqMaxLen;
    private double seqAvgLen;
    private double seqStdDLen;
    private long seqTotalLen;

    public EnsemblGenome(String categoryName, String commonName, String scientificName, Alphabet alphabet, String path, Pattern filePattern) {
      Matcher m = releasePattern.matcher(path);
      if (!m.matches()) throw new IllegalArgumentException("Path does not include release version!");
      this.categoryName = categoryName;
      this.commonName = commonName;
      this.scientificName = scientificName;
      this.alphabet = alphabet;
      this.ftpDir = path;
      this.filePattern = filePattern;
      version = m.group(1);
      edition = Integer.parseInt(version, 10);
    }

    public Pattern getFilePattern() {
      return filePattern;
    }

    @Override
    String getRemoteHost() {
      return HOST;
    }

    @Override
    String getRemoteDir() {
      return ftpDir;
    }

    public void setRemoteInfo(String ftpName, long ftpSize) {
      this.ftpName = ftpName;
      this.ftpSize = ftpSize;
    }

    @Override
    String getRemoteName() {
      return ftpName;
    }

    @Override
    long getRemoteSize() {
      return ftpSize;
    }

    @Override
    public int getRetrieverId() {
      return ENSEMBL_RETRIEVER_ID;
    }

    @Override
    public String getCategoryName() {
      return categoryName;
    }

    @Override
    public String getListingName() {
      return commonName;
    }

    @Override
    public Alphabet getSequenceAlphabet() {
      return alphabet;
    }

    @Override
    public int getSequenceEdition() {
      return edition;
    }

    @Override
    public String getSequenceVersion() {
      return version;
    }

    @Override
    public String generateLocalName() {
      String name = commonName.replaceAll("[^a-zA-Z0-9\\p{Z}\\s_\\.-]", "");
      name = name.replaceAll("[\\p{Z}\\s]+", "_");
      return "ensembl_" + name + "_" + version;
    }

    @Override
    public String generateDescription() {
      return "";
    }

    @Override
    public void setPackedFile(File file) {
      packedFile = file;
    }

    @Override
    public File getPackedFile() {
      return packedFile;
    }

    @Override
    public void setSequenceFile(File file) {
      sequenceFile = file;
    }

    @Override
    public File getSequenceFile() {
      return sequenceFile;
    }

    @Override
    public void setBgFile(File file) {
      bgFile = file;
    }

    @Override
    public File getBgFile() {
      return bgFile;
    }

    @Override
    public void setStats(long count, long minLen, long maxLen, double avgLen,
        double stdDLen, long totalLen) {
      this.seqCount = count;
      this.seqMinLen = minLen;
      this.seqMaxLen = maxLen;
      this.seqAvgLen = avgLen;
      this.seqStdDLen = stdDLen;
      this.seqTotalLen = totalLen;
    }

    @Override
    public long getSequenceCount() {
      return seqCount;
    }

    @Override
    public long getTotalLength() {
      return seqTotalLen;
    }

    @Override
    public long getMinLength() {
      return seqMinLen;
    }

    @Override
    public long getMaxLength() {
      return seqMaxLen;
    }

    @Override
    public double getAverageLength() {
      return seqAvgLen;
    }

    @Override
    public double getStandardDeviationLength() {
      return seqStdDLen;
    }
  }
  private static class SequenceFileFilter implements FTPFileFilter {
    private Pattern pattern;
    private SequenceFileFilter(Pattern pattern) {
      this.pattern = pattern;
    }

    @Override
    public boolean accept(FTPFile ftpFile) {
      return ftpFile != null && !ftpFile.isDirectory() && pattern.matcher(ftpFile.getName()).matches();
    }
  }
}
