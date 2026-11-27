# BEAST 2 launcher shared by the run scripts (sourced, not executed).
# Uses a `beast` launcher with the MultiTypeSpikeModel package installed, or a
# standalone package jar when BEAST_JAR is set (JAVAFX_LIB: JavaFX module path).

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

beast2() {
  if [ -n "${BEAST_JAR:-}" ]; then
    java ${JAVAFX_LIB:+--module-path "$JAVAFX_LIB" --add-modules javafx.controls,javafx.fxml} \
      -jar "$BEAST_JAR" -version_file "$REPO_ROOT/code/version.xml" "$@"
  else
    beast "$@"
  fi
}
