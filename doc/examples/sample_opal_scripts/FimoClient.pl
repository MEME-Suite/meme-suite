# This script submits a FASTA file to the MEME web service at NBCR
# and downloads the resulting output to the directory meme_out.
# Based on the script pdb2pqrclient.pl included in the 1.92 Opal-Perl
# toolkit, available at http://www.nbcr.net/software/opal/

use strict;
use warnings;

# Import the Opal libraries
use OpalServices;
use OpalTypes;
# Import other libraries
use Fcntl;
use File::Basename;
use File::Spec::Functions;

my ($location, $memeService, $result, $req, $commandline, $fh, $motif, $fasta,
  $fastaFile, $motifFile, $fastaInputFile, $motifInputFile, $status, $statuscode,
  $jobid, $output_dir, $output, $outfile);
# Set the location of our service as well as the name of the FASTA file to input
# A list of NBCR services can be found at http://ws.nbcr.net/opal2/dashboard?command=serviceList
$location = "http://ws.nbcr.net/opal2/services/FIMO_4.9.0";

# Instantiate a new service object to interact with.  Pass it the service location
$memeService = OpalServices->new(service_url => $location);

# Make a remote invocation using the service object to retrieve the application metadata
# including the usage statement.
$result = $memeService->getAppMetadata();
print "App Metadata:\n";
print "\tUsage: ", $result->getUsage(),"\n";
print "\tInfo:\n";
print $result->getInfo(), "\n";

# Similar invocation for getting the application configuration
$result = $memeService->getAppConfig();
print "\nApp Config:\n";
print "\tBinary Location: ", $result->getBinaryLocation(),"\n";
print "\tDefault Args: ", (defined($result->getDefaultArgs()) ? $result->getDefaultArgs() : ""),"\n";

# Instantiate a new job request
$req = JobInputType->new();

# inputs
$fastaFile = "crp0.fasta";
$motifFile = "crp0.meme.xml";

# Set the command-line arguments for the job. Note that all
# the MEME Suite programs have a webservice program that invokes them.
#
# fimo_webservice [options] <motifs> <db seqs>
#
#  Options:
#    -upseqs <file>    uploaded sequences
#    -pvthresh <pv>    output p-value threshold
#    -norc             scan given strand only
#    -help             brief help message
# 
$commandline = "-upseqs $fastaFile $motifFile";
# 
# Alternatively, use a database like the preloaded
# Saccaromyces cerevisiae genome.
#
#$commandline = "$motifFile saccharomyces_cerevisiae.na"
$req->setArgs($commandline);

# Get contents of local files to be used as input
sysopen($fh, $fastaFile, O_RDONLY);
$fasta = do {local $/; <$fh>}; # slurp file
close $fh;
sysopen($fh, $motifFile, O_RDONLY);
$motif = do {local $/; <$fh>}; # slurp file
close $fh;

# Set name and content of remote input file.
# Two input files are used, the motif file
#and the FASTA file.
$fastaInputFile = InputFileType->new($fastaFile, $fasta);
$motifInputFile = InputFileType->new($motifFile, $motif);
$req->setInputFile($motifInputFile, $fastaInputFile);

# Launch the job and retrieve job ID
$result = $memeService->launchJob($req);
print "Job Launched:\n";
print "\tCode: ", $result->getCode(),"\n";
print "\tMessage: ", $result->getMessage(),"\n";
print "\tBase URL: ", $result->getBaseURL(),"\n";

# Loop until job is complete (GRAM status 8 = Finished)
$statuscode = 0;
$jobid = $result->getJobID();
while ($statuscode != 8) {
  $status = $memeService->queryStatus($jobid);
  $statuscode=$status->getCode();
  print "Query Status:\n";
  print "\tCode: ", $status->getCode(),"\n";
  print "\tMessage: ", $status->getMessage(),"\n";
  print "\tBase URL: ", $status->getBaseURL(),"\n";
  last if $statuscode == 8;
  sleep(5);
}

# Download the output files for the job.

# Create output directory
$output_dir = "fimo_out";
mkdir $output_dir;

print "About to get outputs of job id: $jobid\n";
# Retreive output object
$output = $memeService->getOutputs($jobid);

# The services writes stdout and stderr to
# files that don't show up in the list of output
# files, so we handle stdout and stderr separately.
print "Downloading standard out\n";
$req = OutputsByNameInputType->new($jobid, "stdout.txt");
$result = $memeService->getOutputAsBase64ByName($req);
$outfile = $output_dir . "/stdout.txt";
sysopen($fh, $outfile, O_CREAT | O_TRUNC | O_WRONLY) or die("Failed to open file $outfile for writing.");
print $fh $result;
close $fh;

print "Downloading standard error\n";
$req = OutputsByNameInputType->new($jobid, "stderr.txt");
$result = $memeService->getOutputAsBase64ByName($req);
$outfile = $output_dir . "/stderr.txt";
sysopen($fh, $outfile, O_CREAT | O_TRUNC | O_WRONLY) or die("Failed to open file $outfile for writing.");
print $fh $result;
close $fh;

# Download all other output files
print "\nDownloading output files - : \n";
my @list = $output->getFiles();
foreach (@list) {
  print "\t", $_->getName(), ": ", $_->getURL(),"\n";
  $req = OutputsByNameInputType->new($jobid, $_->getName());
  $result = $memeService->getOutputAsBase64ByName($req);
  $outfile = catfile($output_dir, $_->getName());
  sysopen($fh, $outfile, O_CREAT | O_TRUNC | O_WRONLY) or die("Failed to open file $outfile for writing.");
  print $fh $result;
  close $fh;
}

exit 0;
