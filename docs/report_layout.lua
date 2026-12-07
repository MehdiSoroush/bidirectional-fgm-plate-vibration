function Math(m)
  if m.mathtype == "DisplayMath" then
    return pandoc.RawInline("latex", "\\begin{equation}\n" .. m.text .. "\n\\end{equation}")
  end
end
