package edu.sdsc.nbcr.opal2;

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.Instant;
import java.util.HashMap;
import java.util.Map;
import java.util.Properties;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Persists a {@link JobRecord} as a small properties file inside the job's own
 * working directory, and reconstructs known jobs by scanning those directories
 * at startup. Replaces the old Hibernate-backed job-state database: since the
 * library now shares a process lifecycle with its caller, state only needs to
 * survive that process's own restarts, and the job's working directory already
 * exists and is the natural place to keep it.
 */
final class JobStateStore {

    private static final Logger logger = Logger.getLogger(JobStateStore.class.getName());
    static final String STATE_FILE_NAME = ".opal2.state";

    private JobStateStore() {
    }

    static void save(JobRecord record) {
        Properties props = new Properties();
        props.setProperty("jobId", record.getJobId());
        props.setProperty("serviceName", record.getServiceName());
        props.setProperty("status", record.getStatus().name());
        putIfPresent(props, "message", record.getMessage());
        putIfPresent(props, "drmaaHandle", record.getDrmaaHandle());
        putIfPresent(props, "submitTime", record.getSubmitTime());
        putIfPresent(props, "activationTime", record.getActivationTime());
        putIfPresent(props, "completionTime", record.getCompletionTime());

        Path stateFile = record.getWorkingDir().resolve(STATE_FILE_NAME);
        try (OutputStream out = Files.newOutputStream(stateFile)) {
            props.store(out, "Opal2 job state - do not edit");
        } catch (IOException e) {
            logger.log(Level.WARNING, "Failed to persist state for job " + record.getJobId(), e);
        }
    }

    private static void putIfPresent(Properties props, String key, String value) {
        if (value != null) props.setProperty(key, value);
    }

    private static void putIfPresent(Properties props, String key, Instant value) {
        if (value != null) props.setProperty(key, Long.toString(value.toEpochMilli()));
    }

    private static JobRecord load(Path workingDir) throws IOException {
        Path stateFile = workingDir.resolve(STATE_FILE_NAME);
        if (!Files.isRegularFile(stateFile)) return null;

        Properties props = new Properties();
        try (InputStream in = Files.newInputStream(stateFile)) {
            props.load(in);
        }

        String jobId = props.getProperty("jobId");
        String serviceName = props.getProperty("serviceName");
        if (jobId == null || serviceName == null) return null;

        JobRecord record = new JobRecord(jobId, serviceName, workingDir);
        record.setStatus(JobStatusCode.valueOf(props.getProperty("status", "UNKNOWN")));
        record.setMessage(props.getProperty("message"));
        record.setDrmaaHandle(props.getProperty("drmaaHandle"));
        record.setSubmitTime(parseInstant(props.getProperty("submitTime")));
        record.setActivationTime(parseInstant(props.getProperty("activationTime")));
        record.setCompletionTime(parseInstant(props.getProperty("completionTime")));
        return record;
    }

    private static Instant parseInstant(String millis) {
        return millis == null ? null : Instant.ofEpochMilli(Long.parseLong(millis));
    }

    /**
     * Scans every immediate subdirectory of {@code jobsBaseDir} for a state file,
     * reconstructing a record for each job found. Called once, at startup.
     */
    static Map<String, JobRecord> scan(File jobsBaseDir) {
        Map<String, JobRecord> records = new HashMap<>();
        File[] dirs = jobsBaseDir.listFiles(File::isDirectory);
        if (dirs == null) return records;
        for (File dir : dirs) {
            try {
                JobRecord record = load(dir.toPath());
                if (record != null) records.put(record.getJobId(), record);
            } catch (IOException e) {
                logger.log(Level.WARNING, "Failed to read job state in " + dir, e);
            }
        }
        return records;
    }
}
