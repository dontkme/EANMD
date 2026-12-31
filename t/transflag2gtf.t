#!/usr/bin/perl
use strict;
use warnings;
use Test::More;
use File::Temp qw(tempdir);
use File::Spec;
use Cwd qw(abs_path);

# https://github.com/dontkme/EANMD/issues/3
#
# TransFlag2GTF.pl has no test suite, so the two things GH#3 is about had no
# home: the gene name and the chromosome must be read out of the AS events
# column correctly, and a row that does not have the three groups must say so
# rather than filling the GTF with empty fields.

my $root   = abs_path( File::Spec->catdir( dirname(__FILE__), '..' ) );
my $script = File::Spec->catfile( $root, 'TransFlag2GTF.pl' );
ok( -f $script, "TransFlag2GTF.pl exists" );

my $tmp = tempdir( CLEANUP => 1 );

sub run_script {
  my ($name, $input, @opts) = @_;
  my $infile  = File::Spec->catfile( $tmp, "$name.txt" );
  my $outpref = File::Spec->catfile( $tmp, $name );
  open my $fh, '>', $infile or die "cannot write $infile: $!";
  print {$fh} $input;
  close $fh;

  # the script prints its diagnostics to STDOUT and warns on STDERR; both are
  # part of what the user sees, so both are captured
  my @cmd = ($^X, $script, '-o', $outpref, @opts, $infile);
  my $shell = join ' ', map { /[^\w\/.=-]/ ? "'$_'" : $_ } @cmd;
  my $out = do {
    local $/;
    open my $FH, '-|', "$shell 2>&1" or die "cannot run: $!";
    <$FH>;
  };
  my $gtf_file = "$outpref.gtf";
  my $gtf = -f $gtf_file
    ? do { open my $g, '<', $gtf_file or die; local $/; <$g> }
    : do { warn "DBG no gtf at $gtf_file\n"; '' };
  return ($out, $gtf);
}

# --- the documented example, with the gene name in the AS events column -----
#
# "Flna_chrX:74240815:74240872:-@..." must give gene_name "Flna" AND a
# chromosome taken from after the separator. Before the fix the name was right
# but the sequence-name column still read "Flna_chrX".
{
  my ($out, $gtf) = run_script(
    'named',
    qq{Flna\t"Flna_chrX:74240815:74240872:-\@Flna_chrX:74240412:74240550:-\@Flna_chrX:74241102:74241303:-"\tENSMUSG00000031328\n},
  );
  like( $gtf, qr/gene_name "Flna";/, 'gene_name comes from before the separator' );
  my ($seqname) = $gtf =~ /^(\S+)\tEANMD\t/m;
  is( $seqname, 'X', 'the sequence name is the chromosome after the separator' );
  is( scalar(() = $gtf =~ /^chrX\tEANMD/m), 0,
      'the sequence name no longer carries the gene name' );
  is( scalar(() = $gtf =~ /gene_source "(US|SE|DS)"/mg), 3,
      'all three features are still written' );
}

# --- a row with no separator at all is unchanged ---------------------------
{
  my ($out, $gtf) = run_script(
    'bare',
    qq{Flna\t"chrX:74240815:74240872:-\@chrX:74240412:74240550:-\@chrX:74241102:74241303:-"\tENSMUSG00000031328\n},
  );
  my ($seqname) = $gtf =~ /^(\S+)\tEANMD\t/m;
  is( $seqname, 'chrX', 'a group with no separator keeps its whole first field' );
}

# --- a short row reports itself instead of warning -------------------------
{
  my ($out, $gtf) = run_script(
    'short',
    qq{TX1\t"chr1:100:200:-\@chr1:150:180:-\@chr1:300:400:-"\tE1\n}
  . qq{TX2\t"chr1:100:200:-"\tE2\n},
  );
  like( $out, qr/AS event group\(s\) in column 2, expected 3/,
       'a short row says how many groups it had' );
  like( $out, qr/Check that -i 2 is the AS events column/,
       'and points at the option that selects the column' );
  unlike( $out, qr/Use of uninitialized value \$AS_detail/,
       'and no longer warns about uninitialized $AS_detail' );
  is( scalar(() = $gtf =~ /gene_source "/mg), 3,
      'the good row still produces its three features' );
}

done_testing();

sub dirname {
  my ($path) = @_;
  my $vol = $path; $vol =~ s{/.*$}{};
  $path =~ s{^$vol}{};
  $path =~ s{/?[^/]*$}{};
  return length $path ? "$vol$path" : ( $vol || '.' );
}
