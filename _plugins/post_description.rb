# Jekyll's default excerpt can be just a style block. Use the first paragraph
# of prose when the author supplied neither a description nor an excerpt.
Jekyll::Hooks.register :posts, :pre_render do |post|
  next unless post.data["description"].to_s.strip.empty?
  next if post.data["excerpt"].is_a?(String)

  html = post.site.find_converter_instance(Jekyll::Converters::Markdown).convert(post.content)
  filters = Object.new.extend(Liquid::StandardFilters)
  text = html.scan(%r{<p\b[^>]*>(.*?)</p>}im).flatten.lazy
             .map { |p| filters.strip_html(p).split.join(" ") }
             .find { |p| !p.empty? && !p.match?(/\{[\{%]/) }

  post.data["description"] = text ? filters.truncate(text, 150, "…") : post.data["title"]
end
