package edu.sdsc.nbcr.opal2;

import java.io.File;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.Instant;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Deque;
import java.util.List;
import java.util.Map;
import java.util.Random;
import java.util.StringTokenizer;
import java.util.concurrent.ConcurrentHashMap;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Launches and tracks jobs in-process, via DRMAA or a local subprocess depending
 * on {@link ServerConfig#backend()}. Replaces the Axis SOAP service
 * {@code AppServiceImpl} used to implement: since there's no more network/servlet
 * boundary, callers construct one instance (typically one per web application) and
 * call it directly.
 */
public final class OpalJobService {

    private static final Logger logger = Logger.getLogger(OpalJobService.class.getName());

    private final ServerConfig serverConfig;
    private final Map<String, JobRecord> jobs;
    private final Random rand = new Random();

    public OpalJobService(ServerConfig serverConfig) {
        if (!serverConfig.jobsBaseDir().isDirectory()) {
            throw new IllegalArgumentException(
                    "Jobs base directory does not exist: " + serverConfig.jobsBaseDir());
        }
        this.serverConfig = serverConfig;
        this.jobs = new ConcurrentHashMap<>(JobStateStore.scan(serverConfig.jobsBaseDir()));
    }

    /**
     * Creates a job working directory, stages the given input files into it, and
     * submits the job via the configured {@link JobBackend}. Returns immediately
     * with the new job's ID; a background thread tracks the job through to
     * completion.
     */
    public String launchJob(String serviceName, ToolConfig toolConfig, String argList,
                             Integer numProcs, List<InputFile> inputFiles)
            throws JobLaunchException {

        String jobId = serviceName + "-" + System.currentTimeMillis() + "-" + Math.abs(rand.nextInt());
        Path workingDir = serverConfig.jobsBaseDir().toPath().resolve(jobId);
        try {
            Files.createDirectory(workingDir);
        } catch (IOException e) {
            throw new JobLaunchException("Can't create working directory " + workingDir, e);
        }

        try {
            for (InputFile file : inputFiles) {
                file.writeTo(workingDir.resolve(file.name()));
            }
        } catch (IOException e) {
            throw new JobLaunchException("Can't stage input file for job " + jobId, e);
        }

        validateArgList(argList);

        JobRecord record = new JobRecord(jobId, serviceName, workingDir);
        record.setStatus(JobStatusCode.PENDING);
        record.setMessage("Launching executable");
        record.setSubmitTime(Instant.now());
        jobs.put(jobId, record);
        JobStateStore.save(record);

        String handle = (serverConfig.backend() == JobBackend.FORK)
                ? ForkJobManager.launchJob(toolConfig, argList, workingDir.toString())
                : DRMAAJobManager.launchJob(toolConfig, serverConfig, argList, numProcs, workingDir.toString());
        record.setDrmaaHandle(handle);
        JobStateStore.save(record);

        Thread monitor = new Thread(() -> manageJob(record, handle), "opal-job-" + jobId);
        monitor.setDaemon(true);
        monitor.start();

        return jobId;
    }

    private void validateArgList(String argList) throws JobLaunchException {
        if (argList == null) return;
        StringTokenizer tokens = new StringTokenizer(argList);
        while (tokens.hasMoreTokens()) {
            String next = tokens.nextToken();
            if (next.startsWith(File.separator) || next.startsWith("~")) {
                boolean allowed = false;
                for (String allowedPrefix : serverConfig.allowedPathPrefixes()) {
                    if (next.startsWith(allowedPrefix)) {
                        allowed = true;
                        break;
                    }
                }
                if (!allowed) {
                    throw new JobLaunchException(
                            "Arguments are not allowed to begin with: " + File.separator + " or ~");
                }
            }
            if (next.contains("..")) {
                throw new JobLaunchException("Arguments are not allowed to include: ..");
            }
        }
    }

    private void manageJob(JobRecord record, String handle) {
        boolean fork = serverConfig.backend() == JobBackend.FORK;
        try {
            if (fork) {
                ForkJobManager.waitForActivation(handle);
            } else {
                DRMAAJobManager.waitForActivation(handle);
            }
            record.setStatus(JobStatusCode.ACTIVE);
            record.setActivationTime(Instant.now());
            record.setMessage("Execution in progress");
            JobStateStore.save(record);

            JobStatusCode finalStatus = fork
                    ? ForkJobManager.waitForCompletion(handle)
                    : DRMAAJobManager.waitForCompletion(handle);

            Path stdOut = record.getWorkingDir().resolve("stdout.txt");
            Path stdErr = record.getWorkingDir().resolve("stderr.txt");
            if (!Files.exists(stdOut) || !Files.exists(stdErr)) {
                record.setStatus(JobStatusCode.FAILED);
                record.setMessage("Standard output or error file is missing");
                record.setCompletionTime(Instant.now());
                JobStateStore.save(record);
                return;
            }

            record.setStatus(finalStatus);
            record.setMessage(finalStatus == JobStatusCode.DONE
                    ? "Execution complete - check outputs to verify successful execution"
                    : "Execution failed");
            record.setCompletionTime(Instant.now());
            JobStateStore.save(record);
            logger.info("Execution complete for job: " + record.getJobId());
        } catch (JobLaunchException e) {
            logger.log(Level.SEVERE, "Job " + record.getJobId() + " failed", e);
            record.setStatus(JobStatusCode.FAILED);
            record.setMessage(e.getMessage());
            record.setCompletionTime(Instant.now());
            JobStateStore.save(record);
        }
    }

    /**
     * Returns the job's current status, or null if the job is unknown (e.g. its
     * working directory has since been cleaned up).
     */
    public JobStatusCode queryStatus(String jobId) {
        JobRecord record = jobs.get(jobId);
        return record == null ? null : record.getStatus();
    }

    /**
     * Returns the job's working directory, or null if the job is unknown.
     */
    public File getWorkingDir(String jobId) {
        JobRecord record = jobs.get(jobId);
        return record == null ? null : record.getWorkingDir().toFile();
    }

    /**
     * Lists every output file the job has produced so far (or its final outputs,
     * once it has completed), recursively, excluding this library's own state file.
     */
    public List<OutputFile> getOutputs(String jobId) {
        JobRecord record = jobs.get(jobId);
        if (record == null) return List.of();
        return walkOutputs(record.getWorkingDir());
    }

    public void destroyJob(String jobId) throws JobLaunchException {
        JobRecord record = jobs.get(jobId);
        if (record == null || record.getDrmaaHandle() == null) return;
        if (serverConfig.backend() == JobBackend.FORK) {
            ForkJobManager.destroyJob(record.getDrmaaHandle());
        } else {
            DRMAAJobManager.destroyJob(record.getDrmaaHandle());
        }
        record.setStatus(JobStatusCode.FAILED);
        record.setMessage("Job destroyed on user request");
        record.setCompletionTime(Instant.now());
        JobStateStore.save(record);
    }

    private List<OutputFile> walkOutputs(Path workingDir) {
        List<OutputFile> results = new ArrayList<>();
        Deque<Path> pending = new ArrayDeque<>();
        pending.push(workingDir);
        while (!pending.isEmpty()) {
            Path dir = pending.pop();
            File[] children = dir.toFile().listFiles(this::isReadableAndNotASymlink);
            if (children == null) continue;
            for (File child : children) {
                if (child.getName().equals(JobStateStore.STATE_FILE_NAME)) continue;
                if (child.isDirectory()) {
                    pending.push(child.toPath());
                } else {
                    String relativeName = workingDir.relativize(child.toPath()).toString();
                    results.add(new OutputFile(relativeName, child.toPath()));
                }
            }
        }
        return results;
    }

    private boolean isReadableAndNotASymlink(File file) {
        try {
            return file.canRead() && file.getAbsolutePath().equals(file.getCanonicalPath());
        } catch (IOException e) {
            return false;
        }
    }
}
