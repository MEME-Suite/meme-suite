package edu.sdsc.nbcr.opal2;

/**
 * Which mechanism {@link OpalJobService} uses to actually run a job. This is
 * a deployment-time choice (set once in {@link ServerConfig}), not something
 * switched per job.
 */
public enum JobBackend {
    /** Submit to a Grid Engine cluster via DRMAA. */
    DRMAA,
    /** Run the job as a local subprocess. For systems with no DRMAA/cluster available. */
    FORK
}
