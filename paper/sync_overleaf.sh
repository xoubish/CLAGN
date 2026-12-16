#!/bin/sh
# Sync this folder (paper/) with the Overleaf project, without sending the rest of the repository.
#
#   sh paper/sync_overleaf.sh pull  bring Overleaf edits into paper/ (a merge commit in this repository)
#   sh paper/sync_overleaf.sh push  send the committed state of paper/ to Overleaf
#
# Run it with sh: Overleaf drops the executable bit.
# Commit your changes to paper/ before either command. Push refuses to run if Overleaf has
# edits that have not been pulled yet, so nothing written on Overleaf is overwritten.
set -e
cd "$(git rev-parse --show-toplevel)"
REMOTE=overleaf; BRANCH=main; PREFIX=paper

if [ -n "$(git status --porcelain -- $PREFIX)" ]; then
    echo "Uncommitted changes in $PREFIX/. Commit them first." >&2; exit 1
fi
git fetch -q $REMOTE

pull() {
    if [ "$(git rev-parse $REMOTE/$BRANCH^{tree})" = "$(git rev-parse HEAD:$PREFIX)" ] && git merge-base --is-ancestor $REMOTE/$BRANCH HEAD; then
        echo "Already up to date with Overleaf."; return
    fi
    git merge -X subtree=$PREFIX --allow-unrelated-histories -m "Sync $PREFIX/ with Overleaf" $REMOTE/$BRANCH
}

case "$1" in
pull)
    pull ;;
push)
    if ! git merge-base --is-ancestor $REMOTE/$BRANCH HEAD; then
        echo "Overleaf has edits that are not in this repository. Run: $0 pull" >&2; exit 1
    fi
    if [ "$(git rev-parse $REMOTE/$BRANCH^{tree})" = "$(git rev-parse HEAD:$PREFIX)" ]; then
        echo "Overleaf already has this version."; exit 0
    fi
    new=$(git commit-tree HEAD:$PREFIX -p $REMOTE/$BRANCH -m "Update from repository ($(git rev-parse --short HEAD))")
    git push $REMOTE $new:$BRANCH
    git fetch -q $REMOTE
    git merge -q -s ours -m "Record push of $PREFIX/ to Overleaf" $REMOTE/$BRANCH
    echo "Pushed $PREFIX/ to Overleaf." ;;
*)
    echo "usage: $0 pull|push" >&2; exit 1 ;;
esac
