# FimoUnit.pm -- helpers for the fimo-unit-*.test files in tests/scripts.
#
# The tests are run by tests/scripts/test_driver, which `do`es each .test
# file.  Each check below runs the fimo binary on small inputs written by the
# test itself and compares its output with an independent Perl model of FIMO's
# scoring (log-odds of the motif frequencies against the background,
# p-value = exact tail probability of the score under the background,
# q-value = Benjamini-Hochberg style estimate over all scanned positions).
#
# A test that only records current output must say "pins the current output"
# in the comment above it.
package FimoUnit;
use strict;
use warnings;
use Cwd qw(getcwd);
use File::Path qw(mkpath remove_tree);
use Exporter 'import';

our @EXPORT = qw(
	fu_test fu_ok fu_is fu_num fu_like fu_unlike fu_dir fu_write fu_read
	fu_run fu_tsv fu_meme fu_fasta fu_oracle fu_compare_rows fu_gff fu_lines
	fu_comp fu_revcomp fu_tsv_rows fu_xml fu_xml_find fu_xml_text fu_random_seq
);

my @fails;
my $cur_dir;
my $counter = 0;

# Absolute path of the directory the current test may write into.
sub fu_dir { return $cur_dir; }

sub fu_write {
	my ($name, $text) = @_;
	my $path = "$cur_dir/$name";
	open(my $fh, '>', $path) or die "cannot write $path: $!";
	print $fh $text;
	close($fh);
	return $path;
}

sub fu_read {
	my ($path) = @_;
	open(my $fh, '<', $path) or die "cannot read $path: $!";
	local $/;
	my $t = <$fh>;
	close($fh);
	return $t;
}

sub fu_lines {
	my ($text) = @_;
	return split(/\n/, $text);
}

# Record a failed assertion.
sub _fail {
	my ($msg) = @_;
	push(@fails, $msg);
}

sub fu_ok {
	my ($cond, $msg) = @_;
	_fail($msg) unless ($cond);
	return $cond;
}

sub fu_is {
	my ($got, $exp, $msg) = @_;
	my $ok = (!defined($got) && !defined($exp))
		|| (defined($got) && defined($exp) && $got eq $exp);
	_fail(sprintf("%s: got '%s' expected '%s'", $msg,
		defined($got) ? $got : 'undef', defined($exp) ? $exp : 'undef')) unless ($ok);
	return $ok;
}

sub fu_num {
	my ($got, $exp, $tol, $msg) = @_;
	my $ok = defined($got) && defined($exp) && $got =~ /^[-+0-9.eE]+$/
		&& abs($got - $exp) <= $tol;
	_fail(sprintf("%s: got '%s' expected %s +- %s", $msg,
		defined($got) ? $got : 'undef', defined($exp) ? $exp : 'undef', $tol)) unless ($ok);
	return $ok;
}

sub fu_like {
	my ($got, $re, $msg) = @_;
	my $ok = defined($got) && $got =~ $re;
	_fail("$msg: '" . (defined($got) ? substr($got, 0, 300) : 'undef') . "' does not match $re") unless ($ok);
	return $ok;
}

sub fu_unlike {
	my ($got, $re, $msg) = @_;
	my $ok = !defined($got) || $got !~ $re;
	_fail("$msg: text matches $re") unless ($ok);
	return $ok;
}

# Run one named test.  The code ref runs in a fresh directory results/fimo-unit/<name>.
# The result goes to the driver's process_result, so it shows up in make check.
sub fu_test {
	my ($name, $code) = @_;
	if (defined $ENV{FIMO_UNIT_ONLY} && $name !~ /$ENV{FIMO_UNIT_ONLY}/) {
		return;
	}
	@fails = ();
	$cur_dir = getcwd() . "/results/fimo-unit/$name";
	remove_tree($cur_dir) if (-e $cur_dir);
	mkpath($cur_dir);
	my $log = main::get_log_fh();
	print $log '*' x 79 . "\nTest $name ...\n";
	eval { $code->(); 1 } or _fail("died: $@");
	if (@fails) {
		print $log "  $_\n" foreach (@fails);
		main::process_result('FAIL', $name, undef, substr($fails[0], 0, 160));
		print $log "FAILED!\n";
	} else {
		remove_tree($cur_dir);
		main::process_result('PASS', $name);
		print $log "PASSED!\n";
	}
}

# Run fimo.  Returns { exit, signal, stdout, stderr, out_dir }.
# %opt: stdin => path of file for standard input, env => { VAR => value }.
sub fu_run {
	my ($args, %opt) = @_;
	my $bin = "$ENV{MEME_BIN_DIR}/fimo";
	$counter++;
	my $out = "$cur_dir/stdout.$counter";
	my $err = "$cur_dir/stderr.$counter";
	my $pid = fork();
	die "fork failed: $!" unless defined($pid);
	if ($pid == 0) {
		open(STDOUT, '>', $out) or exit(126);
		open(STDERR, '>', $err) or exit(126);
		open(STDIN, '<', defined($opt{stdin}) ? $opt{stdin} : '/dev/null') or exit(126);
		$ENV{OMP_NUM_THREADS} = 1;
		if ($opt{env}) { $ENV{$_} = $opt{env}{$_} foreach (keys %{$opt{env}}); }
		chdir($cur_dir);
		exec {$bin} 'fimo', @$args;
		exit(127);
	}
	waitpid($pid, 0);
	my $st = $?;
	my $res = {
		exit => $st >> 8, signal => $st & 127,
		stdout => fu_read($out), stderr => fu_read($err),
	};
	return $res;
}

# Parse a fimo TSV (file path or text) into a list of hashes; comment lines
# and blank lines are skipped.
sub fu_tsv_rows {
	my ($text) = @_;
	my @rows;
	my @cols;
	foreach my $line (split(/\n/, $text)) {
		next if ($line =~ /^#/ || $line =~ /^\s*$/);
		my @f = split(/\t/, $line, -1);
		if ($f[0] eq 'motif_id') { @cols = @f; next; }
		my %r;
		@r{@cols} = @f;
		push(@rows, \%r);
	}
	return @rows;
}

sub fu_tsv {
	my ($path) = @_;
	return fu_tsv_rows(fu_read($path));
}

sub fu_gff {
	my ($path) = @_;
	my @rows;
	foreach my $line (split(/\n/, fu_read($path))) {
		next if ($line =~ /^#/ || $line =~ /^\s*$/);
		my @f = split(/\t/, $line, -1);
		push(@rows, \@f);
	}
	return @rows;
}

sub fu_comp {
	my ($c) = @_;
	my %m = (A => 'T', C => 'G', G => 'C', T => 'A', U => 'A',
		a => 't', c => 'g', g => 'c', t => 'a', u => 'a');
	return exists $m{$c} ? $m{$c} : $c;
}

sub fu_revcomp {
	my ($s) = @_;
	return join('', map { fu_comp($_) } reverse split(//, $s));
}

# MEME text format motif file.
# %a: alphabet (default 'ACGT'), bg => [..] (default uniform), motifs =>
# [ { id, alt, probs => [[..]..], nsites } ], strands ('+ -' default).
sub fu_meme {
	my (%a) = @_;
	my $alph = $a{alphabet} || 'ACGT';
	my @l = split(//, $alph);
	my $t = defined $a{alphabet_header} ? "MEME version 5\n\n$a{alphabet_header}\n" : "MEME version 5\n\nALPHABET= $alph\n\n";
	$t .= "strands: " . (defined $a{strands} ? $a{strands} : '+ -') . "\n\n";
	my $bg = $a{bg} || [ map { 1 / @l } @l ];
	$t .= "Background letter frequencies\n";
	$t .= join(' ', map { "$l[$_] $bg->[$_]" } 0 .. $#l) . "\n\n";
	foreach my $m (@{$a{motifs}}) {
		my $w = scalar @{$m->{probs}};
		$t .= "MOTIF $m->{id}" . (defined $m->{alt} ? " $m->{alt}" : '') . "\n";
		$t .= sprintf("letter-probability matrix: alength= %d w= %d nsites= %d E= 0\n",
			scalar @l, $w, $m->{nsites} || 20);
		$t .= join(' ', @$_) . "\n" foreach (@{$m->{probs}});
		$t .= "\n";
	}
	return $t;
}

# FASTA from a list of [name, sequence] pairs.  $wrap, when given, wraps lines.
sub fu_fasta {
	my ($seqs, $wrap) = @_;
	my $t = '';
	foreach my $s (@$seqs) {
		$t .= ">$s->[0]\n";
		if ($wrap) {
			my $q = $s->[1];
			while (length($q) > $wrap) { $t .= substr($q, 0, $wrap, '') . "\n"; }
			$t .= "$q\n" if (length($q));
		} else {
			$t .= "$s->[1]\n" if (length($s->[1]));
		}
	}
	return $t;
}

sub _log2 { return log($_[0]) / log(2); }

# Independent model of fimo.
# %a:
#   alphabet => 'ACGT' | 'ACGU'
#   bg => [ probabilities in alphabet order ]  (must be complement-symmetric)
#   motifs => [ { id, alt, probs, nsites } ]
#   seqs => [ [name, sequence] ]  (name used verbatim, offset => coordinate of first base)
#   pseudo => motif pseudocount (0 gives probabilities used as is)
#   strands => 1 (both) or 0 (forward only)
#   max_strand => report the better strand per site
#   complement => { letter => complement letter } for a custom alphabet
#   thresh => p-value threshold (q-values are computed over stored matches only)
# Returns a list of hashes with keys motif alt seq start stop strand score p q site
# (every scoreable window and strand, not yet filtered by threshold).
sub fu_oracle {
	my (%a) = @_;
	my $alph = $a{alphabet} || 'ACGT';
	my @l = split(//, $alph);
	my %idx = map { $l[$_] => $_ } 0 .. $#l;
	my $bg = $a{bg} || [ map { 1 / @l } @l ];
	my $pseudo = defined $a{pseudo} ? $a{pseudo} : 0;
	my $both = defined $a{strands} ? $a{strands} : 1;
	my @out;
	foreach my $m (@{$a{motifs}}) {
		my $w = scalar @{$m->{probs}};
		my $n = $m->{nsites} || 20;
		# frequencies with pseudocount
		my @f;
		for my $i (0 .. $w - 1) {
			for my $k (0 .. $#l) {
				$f[$i][$k] = ($m->{probs}[$i][$k] * $n + $pseudo * $bg->[$k]) / ($n + $pseudo);
			}
		}
		# score matrices; complement index in the alphabet
		my %cm = (A => 'T', C => 'G', G => 'C', T => 'A');
		%cm = (A => 'U', C => 'G', G => 'C', U => 'A') if ($alph =~ /U/);
		%cm = %{$a{complement}} if ($a{complement});
		my $cf = sub { exists $cm{$_[0]} ? $cm{$_[0]} : $_[0] };
		my @comp = $both ? (map { $idx{$cf->($l[$_])} } 0 .. $#l) : ();
		my @mats = ([ map { my $i = $_; [ map { _log2($f[$i][$_] / $bg->[$_]) } 0 .. $#l ] } 0 .. $w - 1 ]);
		if ($both) {
			push(@mats, [ map { my $i = $_; [ map { _log2($f[$w - 1 - $i][$comp[$_]] / $bg->[$_]) } 0 .. $#l ] } 0 .. $w - 1 ]);
		}
		# exact score distribution for the p-value, for each matrix
		my @dists;
		foreach my $mat (@mats) {
			my %d = (0 => 1);
			for my $i (0 .. $w - 1) {
				my %nd;
				foreach my $s (keys %d) {
					for my $k (0 .. $#l) {
						my $ns = sprintf('%.9f', $s + $mat->[$i][$k]);
						$nd{$ns} += $d{$s} * $bg->[$k];
					}
				}
				%d = %nd;
			}
			push(@dists, \%d);
		}
		my @mrows;
		foreach my $sq (@{$a{seqs}}) {
			my ($name, $seq) = @$sq;
			my $off = $a{offset} && defined $a{offset}{$name} ? $a{offset}{$name} : 1;
			for my $p (0 .. length($seq) - $w) {
				my $win = substr($seq, $p, $w);
				my @ix = map { exists $idx{$_} ? $idx{$_} : (exists $idx{uc $_} ? $idx{uc $_} : undef) } split(//, $win);
				next if (grep { !defined } @ix);
				my @site;
				for my $si (0 .. $#mats) {
					my $sc = 0;
					$sc += $mats[$si][$_][$ix[$_]] for 0 .. $w - 1;
					my $pv = 0;
					foreach my $s (keys %{$dists[$si]}) {
						$pv += $dists[$si]{$s} if ($s >= $sc - 1e-7);
					}
					my $site = $si == 0 ? $win : join('', map { $cf->($_) } reverse split(//, ($alph =~ /[a-z]/ ? $win : uc $win)));
					push(@site, {
						motif => $m->{id}, alt => defined $m->{alt} ? $m->{alt} : '',
						seq => $name, start => $off + $p, stop => $off + $p + $w - 1,
						strand => $si == 0 ? '+' : '-', score => $sc, p => $pv, site => $site,
					});
				}
				if ($a{max_strand} && @site == 2) {
					# larger score wins; callers avoid ties
					push(@mrows, $site[1]{score} > $site[0]{score} ? $site[1] : $site[0]);
				} else {
					push(@mrows, @site);
				}
			}
		}
		# q-values: p * N / rank, made monotone, with pi0 = 1 (fewer than 100 p-values)
		my $N = scalar @mrows;
		my $thr = defined $a{thresh} ? $a{thresh} * (1 + 1e-9) : 2;
		die "oracle q-values need fewer than 100 scanned positions" if ($N >= 100);
		my @ps = sort { $a <=> $b } map { $_->{p} } @mrows;
		my %q;
		my $running = 1;
		for (my $i = $#ps; $i >= 0; $i--) {
			# rank counts ties as the larger rank
			my $rank = $i + 1;
			$rank++ while ($rank < @ps && abs($ps[$rank] - $ps[$i]) < 1e-12);
			my $v = $ps[$i] * $N / $rank;
			# only matches that pass the threshold are stored, and only those enter the running minimum
			$running = $v if ($v < $running && $ps[$i] <= $thr);
			$q{sprintf('%.12f', $ps[$i])} = $running;
		}
		$_->{q} = $q{sprintf('%.12f', $_->{p})} foreach (@mrows);
		push(@out, @mrows);
	}
	return @out;
}

# Compare fimo TSV rows (list of hashes) against oracle rows after applying a
# threshold.  Rows are matched on (motif, seq, start, stop, strand).
# %o: thresh, tol_score, tol_p (relative), q => 1 to compare q-values,
#     qtol, text => 1 when the file has no q-value column content.
sub fu_compare_rows {
	my ($label, $got, $exp, %o) = @_;
	my $tol = defined $o{tol_score} ? $o{tol_score} : 1e-5;
	my $ptol = defined $o{tol_p} ? $o{tol_p} : 0.006;
	my %e;
	foreach my $r (@$exp) {
		next if (defined $o{thresh} && $r->{p} > $o{thresh} * (1 + 1e-9));
		$e{join('|', $r->{motif}, $r->{seq}, $r->{start}, $r->{stop}, $r->{strand})} = $r;
	}
	my %g;
	foreach my $r (@$got) {
		my $k = join('|', $r->{motif_id}, $r->{sequence_name}, $r->{start}, $r->{stop}, $r->{strand});
		_fail("$label: duplicate row $k") if (exists $g{$k});
		$g{$k} = $r;
	}
	fu_is(scalar(keys %g), scalar(keys %e), "$label: number of rows");
	foreach my $k (sort keys %e) {
		my $x = $e{$k};
		my $r = $g{$k};
		if (!$r) { _fail("$label: missing row $k (p=$x->{p})"); next; }
		fu_num($r->{score}, $x->{score}, $tol, "$label: score at $k");
		my $rel = $x->{p} > 0 ? abs($r->{'p-value'} - $x->{p}) / $x->{p} : abs($r->{'p-value'});
		_fail("$label: p-value at $k got $r->{'p-value'} expected $x->{p}") if ($rel > $ptol);
		fu_is(uc($r->{matched_sequence}), uc($x->{site}), "$label: matched sequence at $k")
			unless ($o{no_site});
		fu_is($r->{motif_alt_id}, $x->{alt}, "$label: alt id at $k");
		if ($o{q}) {
			my $qt = defined $o{qtol} ? $o{qtol} : 0.006;
			my $qr = $x->{q} > 0 ? abs($r->{'q-value'} - $x->{q}) / $x->{q} : abs($r->{'q-value'});
			_fail("$label: q-value at $k got $r->{'q-value'} expected $x->{q}") if ($qr > $qt);
		}
	}
	foreach my $k (sort keys %g) {
		_fail("$label: unexpected row $k") unless (exists $e{$k});
	}
}

# Deterministic pseudo-random sequence of length $n over $letters.
sub fu_random_seq {
	my ($n, $seed, $letters) = @_;
	$letters = 'ACGT' unless defined $letters;
	my $x = $seed;
	my $k = length($letters);
	return join('', map { $x = ($x * 1103515245 + 12345) % 2147483648; substr($letters, ($x >> 16) % $k, 1) } 1 .. $n);
}

# Parse an XML file with XML::Parser.  Returns the root node
# { name, attrs, text, kids }, or undef when XML::Parser is not installed
# (callers then skip their structural checks).  A parse error dies, which the
# test reports as a failure.
sub fu_xml {
	my ($path) = @_;
	return undef unless (eval { require XML::Parser; 1 });
	my @stack = ({ name => '#root', attrs => {}, text => '', kids => [] });
	my $parser = XML::Parser->new(Handlers => {
		Start => sub {
			my ($e, $name, %attrs) = @_;
			my $n = { name => $name, attrs => {%attrs}, text => '', kids => [] };
			push(@{$stack[-1]{kids}}, $n);
			push(@stack, $n);
		},
		End => sub { pop(@stack); },
		Char => sub { my ($e, $t) = @_; $stack[-1]{text} .= $t; },
	});
	$parser->parsefile($path);
	return $stack[0]{kids}[0];
}

# All descendants of $node (including itself) with element name $name.
sub fu_xml_find {
	my ($node, $name) = @_;
	my @r;
	push(@r, $node) if ($node->{name} eq $name);
	push(@r, fu_xml_find($_, $name)) foreach (@{$node->{kids}});
	return @r;
}

sub fu_xml_text {
	my ($node) = @_;
	my $t = $node->{text};
	$t =~ s/^\s+|\s+$//g;
	return $t;
}

1;
