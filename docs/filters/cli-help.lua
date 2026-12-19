-- Shortcode that inserts a command-line tool's `--help` output as a code
-- block:
--
--     {{< cli-help pyco-eco-prep-sims >}}
--
-- The tool is run from the PATH when the page is rendered, so the
-- environment in which pycoevolity is installed must be active. Help text is
-- wrapped at 80 columns and uncolored, whatever terminal the docs are built
-- from; only stdout is kept, because some tools write a banner to stderr.

local function shell_quote(s)
  return "'" .. s:gsub("'", "'\\''") .. "'"
end

return {
  ["cli-help"] = function(args)
    local tool = pandoc.utils.stringify(args[1])
    local cmd = "COLUMNS=80 NO_COLOR=1 PYTHON_COLORS=0 "
        .. shell_quote(tool) .. " --help 2>/dev/null"
    local handle = io.popen(cmd)
    local text = handle:read("a")
    local ok, _, status = handle:close()
    if not ok or text == "" then
      error("'" .. tool .. " --help' failed (exit status "
          .. tostring(status) .. "); is the environment in which "
          .. "pycoevolity is installed active?")
    end
    text = text:gsub("%s+$", "")
    return pandoc.Blocks({pandoc.CodeBlock(text, pandoc.Attr("", {"default"}))})
  end
}
