package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.util.MultiSourceStatus;
import org.apache.commons.net.ftp.FTPClient;
import org.apache.commons.net.ftp.FTPFile;
import org.apache.commons.net.ftp.FTPFileFilter;
import org.sqlite.SQLiteDataSource;

import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.IOException;
import java.sql.SQLException;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.locks.ReentrantReadWriteLock;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * TODO input description
 */
public class GenbankUpdater extends SequenceUpdater {
  private List<String> groups;
  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.updatedb.genbank");
  private static final String HOST = "ftp.ncbi.nih.gov";
  private static final int GENBANK_RETRIEVER_ID = 2;
  private static Pattern releaseNumPattern = Pattern.compile("^\\s*(\\d+)\\s*$");

  public GenbankUpdater(SQLiteDataSource dataSource,
      ReentrantReadWriteLock dbLock, File binDir, File dbDir,
      ExecutorService worker, MultiSourceStatus multiStatus,
      List<String> groups) {
    super("GenBank Genome Downloader", dataSource, dbLock, binDir, dbDir, worker, multiStatus);
    this.groups = groups;
  }

  protected int queryReleaseNumber(FTPClient ftp) throws IOException {
    final String RELEASE_NUMBER_FILE = "/genbank/GB_Release_Number";
    FTPFile file = ftp.mlistFile(RELEASE_NUMBER_FILE);
    if (file == null) throw new IOException("Could not find the release number file \"" +
        RELEASE_NUMBER_FILE + "\".");
    if (file.isDirectory()) throw new IOException("The release number file \"" +
        RELEASE_NUMBER_FILE + "\" turned out to be a directory.");
    if (file.getSize() > 20) throw new IOException("The release number file \"" +
        RELEASE_NUMBER_FILE + "\" was larger than expected.");
    ByteArrayOutputStream storage = new ByteArrayOutputStream((int)file.getSize());
    if (!ftp.retrieveFile(RELEASE_NUMBER_FILE, storage)) {
      throw new IOException("Failed to retrieve the release number file \"" + RELEASE_NUMBER_FILE + "\".");
    }
    int releaseNumber;
    Matcher m = releaseNumPattern.matcher(storage.toString("UTF-8"));
    if (m.matches()) {
      try {
        releaseNumber = Integer.parseInt(m.group(1), 10);
      } catch (NumberFormatException e) {
        throw new IOException("Could not convert the release number into an " +
            "integer! Text was \"" + storage + "\"");
      }
    } else {
      throw new IOException("The release number file \"" + RELEASE_NUMBER_FILE +
          "\" did not contain a number! Text was \"" + storage + "\"");
    }
    return releaseNumber;
  }

  protected List<GenbankGenome> queryAvailableGenomes(FTPClient ftp) throws IOException {
    progress.setTask("Querying Avaliable Genomes", 0, -1);
    int releaseNumber = queryReleaseNumber(ftp);
    logger.log(Level.INFO, "Got release number " + releaseNumber);
    List<GenbankGenome> genomes = new ArrayList<GenbankGenome>();
    FTPFileFilter filter = new PatternFileFilter(new Pattern[]{Pattern.compile("^.*\\.f[na]a$")});
    for (String group : groups) {
      logger.log(Level.INFO, "Looking for class " + group);
      String genomesPath = "/genbank/genomes/" + group;
      FTPFile[] genomeDirs = ftp.mlistDir(genomesPath);
      for (FTPFile genomeDir : genomeDirs) {
        if (!genomeDir.isDirectory() || genomeDir.getName().equals(".") || genomeDir.getName().equals("..")) continue;
        String id = genomeDir.getName();
        String genomePath = genomesPath + "/" + id;
      }
    }
    return genomes;
  }

  @Override
  public Void call() throws Exception {
    FTPClient ftp = null;
    // get release number from file ftp://ftp.ncbi.nih.gov/genbank/GB_Release_Number
    try {
      logger.log(Level.INFO, "Starting Genbank update");
      ftp = new FTPClient();
      if (!loginFtp(ftp, HOST)) return null;
      List<GenbankGenome> genomes = queryAvailableGenomes(ftp);
      for (GenbankGenome genome : genomes) {
        logger.log(Level.INFO, "Found source " + genome);
      }
      ftp.logout();
      ftp.disconnect();
      waitForWorkerTasks();
      logger.log(Level.INFO, "Finished Genbank update");
    } catch (ExecutionException e) { // only thrown by sequence processor
      cancelWorkerTasks();
      logger.log(Level.SEVERE, "Abandoning GenBank update due to failure to process sequences!", e);
    }
//    catch (SQLException e) {
//      logger.log(Level.SEVERE, "Abandoning GenBank update! Already downloaded sequences will still be processed", e);
//    }
    catch (IOException e) {
      logger.log(Level.SEVERE, "Abandoning GenBank update!", e);
    } catch (InterruptedException e) {
      logger.log(Level.WARNING, "GenBank update interrupted!");
    } catch (RuntimeException e) {
      logger.throwing("GenbankUpdater", "call", e);
      throw e;
    } catch (Error e) {
      logger.throwing("GenbankUpdater", "call", e);
    } finally {
      if (ftp != null && ftp.isConnected()) {
        try {
          ftp.logout();
        } catch (IOException e) { /* ignore */ }
        try {
          ftp.disconnect();
        } catch (IOException e) { /* ignore */ }
      }
    }

    return null;  //To change body of implemented methods use File | Settings | File Templates.
  }

  private class GenbankSequenceProcessor extends SequenceProcessor {
    private GenbankGenome source;

    private GenbankSequenceProcessor(GenbankGenome source) {
      super(dataSource, dbLock, binDir, dbDir, multiStatus);
      this.source = source;
    }

    @Override
    public void process() throws IOException, SQLException, InterruptedException {
      //To change body of implemented methods use File | Settings | File Templates.
    }
  }

  private class GenbankGenome extends FtpSource {
    private int version;
    private String group;
    private String id;
    private Alphabet alphabet;
    private String ftpPath;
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

    public GenbankGenome(int version, String group, String id,
        Alphabet alphabet, String path, String name, long size) {
      this.version = version;
      this.group = group;
      this.id = id;
      this.alphabet = alphabet;
      this.ftpPath = path;
      this.ftpName = name;
      this.ftpSize = size;
    }

    public String toString() {
      return "GenBank v" + version + " " + id + " (" + alphabet + ")";
    }

    @Override
    public String getRemoteHost() {
      return HOST;
    }

    @Override
    public String getRemoteDir() {
      return ftpPath;
    }

    @Override
    public String getRemoteName() {
      return ftpName;
    }

    @Override
    public long getRemoteSize() {
      return ftpSize;
    }

    @Override
    public int getRetrieverId() {
      return GENBANK_RETRIEVER_ID;
    }

    @Override
    public String getCategoryName() {
      return "GenBank " + group;
    }

    @Override
    public String getListingName() {
      return id.replace('_', ' ');
    }

    @Override
    public String getListingDescription() {
      return "GenBank Genome - " + group + " - " + id.replace('_', ' ') + " - " + version;
    }

    @Override
    public Alphabet getSequenceAlphabet() {
      return alphabet;  //To change body of implemented methods use File | Settings | File Templates.
    }

    @Override
    public int getSequenceEdition() {
      return version;
    }

    @Override
    public String getSequenceVersion() {
      return Integer.toString(version);
    }

    @Override
    public String getSequenceDescription() {
      return "Sequences from <a href=\"" + getRemoteUrl() + "\">" +
          getRemoteUrl() + "</a>.";
    }

    @Override
    public String generateLocalName() {
      String name = id;
      name = name.replaceAll("[^a-zA-Z0-9\\p{Z}\\s_\\.-]", "");
      name = name.replaceAll("[\\p{Z}\\s]+", "_");
      return "genbank_" + name + "_" + version;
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
  }
}
