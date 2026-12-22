# Takes the lock of the open file that is standard input, and says so where it
# has to wait. The lock outlives this program: the caller's descriptor holds it.
flock(STDIN, 6) or print(STDERR "waiting for a running compile\n") && flock(STDIN, 2)
  or die "$!\n";
