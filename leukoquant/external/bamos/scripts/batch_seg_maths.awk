# Groups the consecutive seg_maths commands of a generated BaMoS script into one "seg_maths -batch" each: the same
# commands in the same order in one process, which reads every image once instead of once per command (see RunBatch in
# niftyseg/source_latest/seg-apps/seg_maths.cpp). All other lines stay as they are. A group ends at any other command,
# except for an echo of plain text, which is moved before the group.
#
# Usage: awk [-v temporary=<prefixes>] [-v kept=<prefixes>] -f batch_seg_maths.awk script.sh > batched.sh
#   temporary: comma-separated beginnings of the names of files that the script deletes right after the group, so that
#   they are never written.
#   kept: comma-separated beginnings of the names of the only files worth compressing ("-": none); the others are written
#   as uncompressed .nii.gz files.
function finish_group(    i) {
	if (n > 0) {
		print "run_or_stop " program " -batch" (temporary != "" ? " -temporary " temporary : "") (kept != "" ? " -kept " kept : "") " <<'END_OF_BATCH'"
		for (i = 1; i <= n; i++) print commands[i]
		print "END_OF_BATCH"
	}
	n = 0
}
# Only plain words and wildcards: a line with quotes, variables, pipes or redirections is left to the shell
$1 ~ /(^|\/)seg_maths$/ && $0 !~ /["'$`|&;<>(){}\\#]/ {
	if (n > 0 && $1 != program) finish_group()
	program = $1
	sub(/^[ \t]*[^ \t]+[ \t]+/, "")
	commands[++n] = $0
	next
}
n > 0 && /^echo "[^"$`\\]*"[ \t]*$/ { print; next }
{ finish_group(); print }
END { finish_group() }
