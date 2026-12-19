package edu.sdsc.nbcr.opal2;

import java.nio.file.Path;
import java.time.Instant;

/**
 * In-memory record of a job's state, backed by a state file in the job's own
 * working directory (see {@link JobStateStore}) so it survives a process restart.
 */
final class JobRecord {

    private final String jobId;
    private final String serviceName;
    private final Path workingDir;

    private volatile JobStatusCode status = JobStatusCode.UNKNOWN;
    private volatile String message;
    private volatile String drmaaHandle;
    private volatile Instant submitTime;
    private volatile Instant activationTime;
    private volatile Instant completionTime;

    JobRecord(String jobId, String serviceName, Path workingDir) {
        this.jobId = jobId;
        this.serviceName = serviceName;
        this.workingDir = workingDir;
    }

    String getJobId() {
        return jobId;
    }

    String getServiceName() {
        return serviceName;
    }

    Path getWorkingDir() {
        return workingDir;
    }

    JobStatusCode getStatus() {
        return status;
    }

    void setStatus(JobStatusCode status) {
        this.status = status;
    }

    String getMessage() {
        return message;
    }

    void setMessage(String message) {
        this.message = message;
    }

    String getDrmaaHandle() {
        return drmaaHandle;
    }

    void setDrmaaHandle(String drmaaHandle) {
        this.drmaaHandle = drmaaHandle;
    }

    Instant getSubmitTime() {
        return submitTime;
    }

    void setSubmitTime(Instant submitTime) {
        this.submitTime = submitTime;
    }

    Instant getActivationTime() {
        return activationTime;
    }

    void setActivationTime(Instant activationTime) {
        this.activationTime = activationTime;
    }

    Instant getCompletionTime() {
        return completionTime;
    }

    void setCompletionTime(Instant completionTime) {
        this.completionTime = completionTime;
    }
}
