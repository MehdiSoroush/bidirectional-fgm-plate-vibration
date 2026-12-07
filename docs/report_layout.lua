function Math(m)
  if m.mathtype == "DisplayMath" then
    local content = m.text:match("^%s*(.-)%s*$")
    return pandoc.RawInline("latex", "\\begin{equation}\n" .. content .. "\n\\end{equation}")
  end
end
