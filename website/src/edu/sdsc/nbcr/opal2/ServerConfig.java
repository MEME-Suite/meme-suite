package edu.sdsc.nbcr.opal2;

import java.io.File;
import java.util.List;

/**
 * Server-wide settings for an {@link OpalJobService} instance, replacing the flat
 * {@code opal.properties} file the old Axis-based server read.
 *
 * @param jobsBaseDir        the directory under which a working directory is created
 *                           for each job; must already exist
 * @param numProcs           the number of processors available for parallel jobs,
 *                           or null if parallel jobs are not supported
 * @param mpiRun             the command used to launch a parallel job (e.g. "mpirun"),
 *                           required only if a {@link ToolConfig} has parallel = true
 * @param defaultDrmaaPE     the DRMAA parallel environment to use when a tool doesn't
 *                           specify its own
 * @param defaultDrmaaQueue  the DRMAA queue to use when a tool doesn't specify its own
 * @param hardLimitSeconds   the hard run-time limit applied to every job, or 0 for none
 * @param allowedPathPrefixes absolute path prefixes an argument is allowed to start
 *                            with (arguments may otherwise not begin with "/" or "~")
 * @param nativeSpecExtra    extra text appended to every job's DRMAA native
 *                           specification (e.g. "-r y" to mark jobs rerunnable on a
 *                           cloud cluster where nodes may be terminated), or null;
 *                           ignored when {@code backend} is {@link JobBackend#FORK}
 * @param backend            which mechanism to use to actually run jobs. Sites
 *                           without a Grid Engine/DRMAA installation available
 *                           should use {@link JobBackend#FORK}.
 */
public record ServerConfig(
        File jobsBaseDir,
        Integer numProcs,
        String mpiRun,
        String defaultDrmaaPE,
        String defaultDrmaaQueue,
        long hardLimitSeconds,
        List<String> allowedPathPrefixes,
        String nativeSpecExtra,
        JobBackend backend) {
}
