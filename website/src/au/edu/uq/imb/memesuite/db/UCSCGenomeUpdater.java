package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.SequenceInfo;
import org.apache.commons.net.ftp.*;
import org.jsoup.Jsoup;
import org.jsoup.nodes.Document;
import org.jsoup.nodes.Element;
import org.jsoup.select.Elements;
import org.sqlite.SQLiteDataSource;

import java.io.*;
import java.util.*;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Query and download available genomes from UCSC's Genome Browser
 */
public class UCSCGenomeUpdater extends  SequenceUpdater {
  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.updatedb.ucsc");
  private static Pattern spacePattern = Pattern.compile("^[\\p{Z}\\s]*$");
  private static final String HOST = "hgdownload.cse.ucsc.edu";
  private static final int UCSC_RETRIEVER_ID = 1;

  public UCSCGenomeUpdater(SQLiteDataSource dataSource, File binDir, File dbDir) {
    super(dataSource, binDir, dbDir);
  }

  private static boolean isSpace(String value) {
    return spacePattern.matcher(value).matches();
  }

  protected List<UCSCGenome> scrapeAvailableGenomes() {
    List<UCSCGenome> genomes = new ArrayList<UCSCGenome>();
    // get a listing of species
    try {
      Document doc = Jsoup.connect("http://genome.ucsc.edu/FAQ/FAQreleases.html").get();
      Elements rows = doc.select("table.descTbl tr");
      String group = null;
      String species = null;
      for (int i = 0; i < rows.size(); i++) {
        Element row = rows.get(i);
        Elements rowItems = row.select("td");
        if (rowItems.size() != 5) continue;
        String speciesOrGroup, version, releaseDate, releaseName, status;
        speciesOrGroup = rowItems.get(0).text();
        version = rowItems.get(1).text();
        releaseDate = rowItems.get(2).text();
        releaseName = rowItems.get(3).text();
        status = rowItems.get(4).text();
        if (!isSpace(speciesOrGroup)) {
          if (isSpace(version) &&  isSpace(releaseDate) && isSpace(releaseName) && isSpace(status)) {
            group = speciesOrGroup;
            continue;
          } else {
            species = speciesOrGroup;
          }
        }
        if (!status.equals("Available") || group == null || species == null) continue;
        genomes.add(new UCSCGenome(group, species, version, releaseDate, releaseName));
      }
    } catch (IOException e) {
      logger.log(Level.SEVERE, "Unable to get species listing");
    }
    return genomes;
  }

  protected boolean determineFtpSource(FTPClient ftp, UCSCGenome genome) throws IOException {
    SequenceFileFilter filter = new SequenceFileFilter(genome.getSequenceVersion());
    String genomePath = "/goldenPath/" + genome.getSequenceVersion() + "/bigZips";
    logger.log(Level.INFO, "Looking for " + genome.getSequenceVersion() + " sequences at " + genomePath);
    FTPFile[] files = ftp.mlistDir(genomePath, filter);
    if (files.length == 0) {
      logger.log(Level.WARNING, "Skipping " + genome.getSequenceVersion() + " as no sequence found.");
      return false;
    }
    FTPFile sequenceFile;
    if (files.length == 1) {
      sequenceFile = files[0];
    } else {
      int priority, bestPriority;
      bestPriority = 4;
      sequenceFile = files[0];
      for (FTPFile file : files) {
        priority = filter.priority(file.getName());
        if (priority < bestPriority) {
          sequenceFile = file;
          bestPriority = priority;
        }
      }
    }
    logger.log(Level.INFO, "Using file " + sequenceFile.getName() + " for " + genome.getSequenceVersion());
    genome.setRemoteInfo(genomePath, sequenceFile.getName(), sequenceFile.getSize());
    return true;
  }

  @Override
  public void run() {
    try {
      // FTP URL: ftp://hgdownload.cse.ucsc.edu/goldenPath/
      List<UCSCGenome> genomes = scrapeAvailableGenomes();
      if (genomes.isEmpty()) {
        logger.log(Level.SEVERE, "Failed parsing the genome releases from the FAQ... No genomes found!");
        return;
      }
      // query the database to see which genomes we already have
      // and remove them so we don't download them again
      Iterator<UCSCGenome> iterator = genomes.iterator();
      while (iterator.hasNext()) {
        UCSCGenome genome = iterator.next();
        if (sourceExists(genome)) {
          iterator.remove();
          logger.log(Level.INFO, "Already have " + genome.generateLocalName());
        }
      }
      if (genomes.isEmpty()) return;
      FTPClient ftp = new FTPClient();
      if (!loginFtp(ftp, HOST)) return;
      for (UCSCGenome genome : genomes) {
        if (!determineFtpSource(ftp, genome)) continue;
        if (!downloadFtpSource(ftp, genome)) continue;
        if (!unpackSequences(genome)) continue;
        if (!processSequences(genome)) continue;
        recordSequences(genome);
        break; //TODO testing
      }
      ftp.logout();
      ftp.disconnect();
    } catch (Exception e) {
      logger.log(Level.SEVERE, "Abandoning Update!", e);
    }
  }

  private static class UCSCGenome extends FtpSource implements SequenceInfo {
    private String group;
    private String species;
    private String version;
    private String releaseDate;
    private String releaseName;
    private int edition;
    private String ftpDir;
    private String ftpName;
    private long ftpSize;
    private File packedFile;
    private File sequenceFile;
    private File bgFile;
    private long seqCount;
    private long seqMinLen;
    private long seqMaxLen;
    private double seqAvgLen;
    private double seqStdDLen;
    private long seqTotalLen;

    private static Pattern editionPattern = Pattern.compile("^[a-zA-Z]+(\\d+)$");

    public UCSCGenome(String group, String species, String version, String releaseDate, String releaseName) {
      Matcher m = editionPattern.matcher(version);
      if (!m.matches()) throw new IllegalArgumentException("UCSC version does not match expected pattern");
      this.group = group;
      this.species = species;
      this.version = version;
      this.releaseDate = releaseDate;
      this.releaseName = releaseName;
      this.edition = Integer.parseInt(m.group(1), 10);
    }

    @Override
    public int getRetrieverId() {
      return UCSC_RETRIEVER_ID;
    }

    @Override
    public String getCategoryName() {
      return "UCSC " + group;
    }

    @Override
    public String getListingName() {
      return species;
    }

    @Override
    public Alphabet getSequenceAlphabet() {
      return Alphabet.DNA;
    }

    @Override
    public int getSequenceEdition() {
      return edition;
    }

    @Override
    public String getSequenceVersion() {
      return version;
    }

    public void setRemoteInfo(String ftpDir, String ftpName, long ftpSize) {
      this.ftpDir = ftpDir;
      this.ftpName = ftpName;
      this.ftpSize = ftpSize;
    }

    @Override
    String getRemoteHost() {
      return HOST;
    }

    @Override
    String getRemoteDir() {
      return ftpDir;
    }

    @Override
    String getRemoteName() {
      return ftpName;
    }

    @Override
    long getRemoteSize() {
      return ftpSize;
    }

    public void setPackedFile(File packedFile) {
      this.packedFile = packedFile;
    }

    public File getPackedFile() {
      return packedFile;
    }

    public void setSequenceFile(File sequenceFile) {
      this.sequenceFile = sequenceFile;
    }

    public File getSequenceFile() {
      return sequenceFile;
    }

    public void setBgFile(File bgFile) {
      this.bgFile = bgFile;
    }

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

    @Override
    public String generateLocalName() {
      return "ucsc_" + version;
    }

    @Override
    public String generateDescription() {
      return "Dataset as used in UCSC Genome Browser " + group + " > " +
          species + " > " + version + " from <a href=\"" + getRemoteUrl() + "\">" +
          getRemoteUrl() + "</a>. Originally released as " + releaseName + " in " +
          releaseDate + ".";
    }
  }

  private static class SequenceFileFilter implements FTPFileFilter {
    private Pattern priority1;
    private Pattern priority2;
    private Pattern priority3;

    public SequenceFileFilter(String version) {
      priority1 = Pattern.compile(
          "^(?:" +
          "chromFa\\.(?:tar\\.gz|zip)|" +
          Pattern.quote(version) + "\\.(?:fa\\.gz|tar\\.gz|zip)" +
          ")$"
      );
      priority2 = Pattern.compile(
          "^(?:" +
          Pattern.quote(version) + "\\.softmask\\.fa\\.gz|" +
          "soft[mM]ask2?\\.(?:fa\\.gz|zip)|"+
          "allFa\\.tar\\.gz|" +
          "GroupFa\\.zip" +
          ")$"
      );
      priority3 = Pattern.compile(
          "^[sS]caffoldFa\\.(?:zip|gz)$"
      );
    }

    public int priority(String name) {
      if (priority1.matcher(name).matches()) {
        return 1;
      } else if (priority2.matcher(name).matches()) {
        return 2;
      } else if (priority3.matcher(name).matches()) {
        return 3;
      }
      return 0;
    }

    @Override
    public boolean accept(FTPFile ftpFile) {
      return ftpFile != null && !ftpFile.isDirectory() && priority(ftpFile.getName()) > 0;
    }
  }
}
