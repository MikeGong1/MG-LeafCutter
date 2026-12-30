// RegTools BED12。两条流程对 blockCount 的判断不同，不能合并成同一筛选。
#pragma once
#include <cstdio>
#include <fstream>
#include <future>
#include <limits>
#include <memory>
#include <zlib.h>
#include <unistd.h>

namespace junctions {
using std::string;
using std::vector;
using std::uint64_t;
using std::uint32_t;

struct Word {
    const char *begin, *end;
    bool is(char c) const { return end == begin+1 && *begin == c; }
    string text() const { return string(begin, end); }
};

inline Word next(const char *&p, const char *end) {
    while (p < end && *p <= ' ') ++p;
    const char *start = p;
    while (p < end && *p > ' ') ++p;
    return {start, p};
}

inline uint64_t number(Word w) {
    if (w.begin == w.end) throw std::runtime_error("缺少整数");
    uint64_t n = 0;
    for (const char *p = w.begin; p < w.end; ++p) {
        const unsigned digit = *p - '0';
        if (digit > 9 || n > (UINT64_MAX - digit)/10)
            throw std::runtime_error("非负整数超出范围或格式错误");
        n = 10*n + digit;
    }
    return n;
}

inline std::pair<uint64_t,uint64_t> pair_of(Word w, char sep) {
    const char *p = std::find(w.begin, w.end, sep);
    if (p == w.end) throw std::runtime_error("缺少数对分隔符");
    return {number({w.begin,p}), number({p+1,w.end})};
}

inline uint64_t key(uint64_t a, uint64_t b) {
    if (a > UINT32_MAX || b > UINT32_MAX) throw std::runtime_error("接头坐标超出 uint32");
    return (a << 32) | b;
}

template<class Fn>
void lines(const char *path, Fn visit) {
    gzFile in = gzopen(path, "rb");
    if (!in) throw std::runtime_error(string("无法打开 ") + path);
    std::unique_ptr<gzFile_s, decltype(&gzclose)> guard(in, gzclose);
    gzbuffer(in, 128*1024);
    vector<char> buf(256*1024);
    size_t used = 0;
    for (;;) {
        int n = gzread(in, buf.data()+used, buf.size()-used);
        if (n <= 0) {
            int code;
            const char *err = gzerror(in, &code);
            if (n < 0 || code < 0) throw std::runtime_error(err);
            if (used) visit(buf.data(), buf.data()+used);
            break;
        }
        const char *p = buf.data(), *end = p + used+n;
        while (const char *nl = static_cast<const char *>(std::memchr(p, '\n', end-p))) {
            visit(p, nl);
            p = nl+1;
        }
        used = end-p;
        std::memmove(buf.data(), p, used);
        if (used == buf.size()) buf.resize(2*used);
    }
}

// 每次只解码一个样本，跨样本复用缓冲。拼接的 gzip member 也按原顺序解码。
struct Reader {
    vector<char> input, decoded;
    std::unique_ptr<libdeflate_decompressor, decltype(&libdeflate_free_decompressor)> decoder{
        libdeflate_alloc_decompressor(), libdeflate_free_decompressor};

    template<class Fn> void read(const char *path, Fn visit) {
        std::ifstream f(path, std::ios::binary | std::ios::ate);
        if (!f) throw std::runtime_error(string("无法打开 ")+path);
        const size_t bytes = f.tellg();
        f.seekg(0);
        input.resize(bytes);
        if (!f.read(input.data(), bytes)) throw std::runtime_error("无法完整读取接头");
        if (!bytes) return;
        size_t used=0, length=0;
        const char *p = input.data();
        if (bytes>=2 && (unsigned char)p[0]==31 && (unsigned char)p[1]==139) {
            if (!decoder) throw std::bad_alloc();
            // 末尾 ISIZE 是最后一段长度，仅用它估计容量。
            size_t expected=0;
            if (bytes>=18) std::memcpy(&expected, p+bytes-4, 4);
            if (decoded.size()<expected) decoded.resize(expected);
            do {
                if (length==decoded.size()) decoded.resize(std::max(size_t(65536),2*length));
                size_t in=0, out=0;
                auto rc=libdeflate_gzip_decompress_ex(decoder.get(),p+used,bytes-used,
                              decoded.data()+length,decoded.size()-length,&in,&out);
                if (rc==LIBDEFLATE_INSUFFICIENT_SPACE) {
                    decoded.resize(2*decoded.size());
                    continue;
                }
                if (rc!=LIBDEFLATE_SUCCESS) throw std::runtime_error("接头 gzip 解码或 CRC 校验失败");
                used+=in;
                length+=out;
            } while (used<bytes);
            p=decoded.data();
        } else length=bytes;
        const char *end=p+length;
        while (p<end) {
            const char *nl=static_cast<const char *>(std::memchr(p,'\n',end-p));
            if (!nl) { visit(p,end); break; }
            visit(p,nl);
            p=nl+1;
        }
    }
};

struct Messages {
    string errors, skipped;
    void print() {
        if (!errors.empty()) PySys_FormatStderr("%s",errors.c_str());
        if (!skipped.empty()) PySys_FormatStdout("%s",skipped.c_str());
    }
};

template<class Fn>
void scan(Reader &reader, const char *path, bool batch, Fn visit, Messages *messages=nullptr) {
    string locus;
    reader.read(path, [&](const char *begin, const char *end) {
        const char *p = begin;
        Word v[12];
        for (auto &field : v) field = next(p, end);
        if (!batch && v[5].begin == v[5].end) {
            messages->errors += string("Error in ")+path+"\n";
            return;
        }
        if (batch) {
            if (v[9].begin == v[9].end) throw std::runtime_error("RegTools 记录缺少 blockCount");
            if (!v[9].is('2')) return;
        } else {
            if (v[11].begin == v[11].end || next(p,end).begin != end)
                throw std::runtime_error("需要 RegTools BED12 输入");
            if (number(v[9]) > 2) {
                messages->skipped.append(begin,end).append("\n\n");
                return;
            }
        }
        if (v[5].is('?')) return;
        auto sizes = pair_of(v[10], ',');
        uint64_t a = number(v[1])+sizes.first;
        uint64_t b = number(v[2])-sizes.second+1;
        const size_t chr=v[0].end-v[0].begin, st=v[5].end-v[5].begin;
        if (locus.size()!=chr+1+st || locus[chr]!=':' ||
            std::memcmp(locus.data(),v[0].begin,chr) || std::memcmp(locus.data()+chr+1,v[5].begin,st)) {
            locus.assign(v[0].begin,chr);
            locus.push_back(':');
            locus.append(v[5].begin,st);
        }
        visit(locus,key(a,b),v[4]);
    });
}

// 始终按首次出现顺序写染色体和链，哈希表只用于定位。
inline bool canonical(const string &name) {
    size_t first = name.compare(0,3,"chr")==0 ? 3 : 0;
    string chr = name.substr(first, name.find(':')-first);
    if (chr=="X" || chr=="Y") return true;
    if (chr.empty() || chr[0]=='0' || chr.size()>2) return false;
    int i = 0;
    for (char c : chr) {
        if (c<'0' || c>'9') return false;
        i = 10*i + c-'0';
    }
    return i <= 22;
}

// 对所有已参与 pooled 的接头分配短编号，将“编号差、计数”以无损变长整数顺序写入暂存。
// 细化完成前不做样本内过滤。第二遍只回放编号，不再解压 BED 或重新做坐标查询。
struct Pool {
    struct Entry {
        uint64_t key, count;
        uint32_t serial;
    };
    // 编号从 1 起，0 是空桶。只追加，不删除。整块释放，避免千万个小节点滞留在堆中。
    struct Group {
        vector<Entry> slots;
        size_t size=0;
        Group() : slots(64) {}
        size_t find(uint64_t k) const {
            uint64_t h=k*UINT64_C(11400714819323198485);
            size_t mask=slots.size()-1;
            size_t i=(h>>32)&mask;
            while (slots[i].serial && slots[i].key!=k) i=(i+1)&mask;
            return i;
        }
        Entry &get(uint64_t k) {
            if (size*10 >= slots.size()*7) {
                vector<Entry> old(2*slots.size());
                old.swap(slots);
                for (auto &v:old)
                    if (v.serial) slots[find(v.key)]=v;
            }
            Entry &entry=slots[find(k)];
            if (!entry.serial) {
                entry.key=k;
                ++size;
            }
            return entry;
        }
        uint32_t serial(uint64_t k) const {
            auto id=slots[find(k)].serial;
            if (!id) throw std::runtime_error("细化接头未在汇总数据中出现");
            return id;
        }
    };
    std::unordered_map<string,Group> groups;
    vector<string> names;
    vector<vector<std::pair<off_t,size_t>>> spans;
    vector<uint32_t> destination;
    size_t unique = 0, rows = 0;
    int fd;

    static void encode(vector<unsigned char> &bytes, uint64_t v) {
        while (v>=128) {
            bytes.push_back((v&127)|128);
            v>>=7;
        }
        bytes.push_back(v);
    }
    static uint64_t decode(const unsigned char *&p, const unsigned char *end) {
        uint64_t v=0;
        for (int shift=0; shift<64 && p<end; shift+=7) {
            const unsigned b=*p++;
            v|=uint64_t(b&127)<<shift;
            if (b<128) return v;
        }
        throw std::runtime_error("接头暂存数据不完整");
    }

    // 解码与分词可并发。只有主线程按清单次序更新 pooled、短编号和文件偏移。
    struct Library {
        struct Chunk {string name; size_t start;};
        vector<Chunk> chunks;
        vector<std::pair<uint64_t,uint64_t>> rows;
        string path;
        Messages messages;
    };

    static Library parse(Reader &reader, const string &path, uint64_t maxlen) {
        Library lib;
        lib.path=path;
        string last;
        bool use=false;
        scan(reader,path.c_str(),false,[&](const string &name,uint64_t k,Word count) {
            if (uint32_t(k)>(k>>32)+maxlen) return;
            if (last!=name) {
                last=name;
                use=canonical(name);
                if (use) lib.chunks.push_back({name,lib.rows.size()});
            }
            if (use) lib.rows.emplace_back(k,number(count));
        }, &lib.messages);
        return lib;
    }

    Pool(PyObject *paths, const char *output, uint64_t maxlen, int fd_, int workers) : fd(fd_) {
        std::unordered_map<string, size_t> columns;
        vector<unsigned char> codes;
        off_t offset=0;
        const size_t n=PyList_Size(paths);
        const size_t q=std::min(n,size_t(std::max(1,workers-1)));
        vector<Reader> readers(q);
        vector<std::future<Library>> futures(q);
        auto load=[&](size_t i) {
            const char *path=PyUnicode_AsUTF8(PyList_GET_ITEM(paths,i));
            if (!path) throw std::runtime_error("文件名格式错误");
            auto policy=workers==1 ? std::launch::deferred : std::launch::async;
            futures[i%q]=std::async(policy,parse,std::ref(readers[i%q]),string(path),maxlen);
        };
        for (size_t i=0;i<q;++i) load(i);
        for (size_t i=0;i<n;++i) {
            Library lib=futures[i%q].get();
            if (i+q<n) load(i+q);
            lib.messages.print();
            auto column=columns.emplace(lib.path, columns.size());
            if (column.second) spans.emplace_back();
            codes.clear();
            uint64_t prev=0;
            for (size_t g=0;g<lib.chunks.size();++g) {
                const auto &chunk=lib.chunks[g];
                const size_t stop=g+1==lib.chunks.size() ? lib.rows.size() : lib.chunks[g+1].start;
                auto &group=groups[chunk.name];
                if (!group.size) names.push_back(chunk.name);
                for (size_t j=chunk.start;j<stop;++j) {
                    auto &row=lib.rows[j];
                    Entry &item=group.get(row.first);
                    if (!item.serial) {
                        if (unique==UINT32_MAX) throw std::runtime_error("接头编号超出 uint32");
                        item.serial=++unique;
                    }
                    const uint64_t count=row.second, id=item.serial;
                    item.count+=count;
                    if (!count) continue;
                    encode(codes,id>=prev ? 2*(id-prev) : 2*(prev-id)-1);
                    encode(codes,count);
                    prev=id;
                }
            }
            if (!codes.empty() && pwrite(fd,codes.data(),codes.size(),offset)!=ssize_t(codes.size()))
                throw std::runtime_error("接头暂存未完整写入");
            spans[column.first->second].emplace_back(offset,codes.size());
            offset+=codes.size();
        }
        write_pooled(output);
    }

    void write_pooled(const char *output) const {
        std::ofstream file(output);
        file.exceptions(std::ios::badbit | std::ios::failbit);
        for (auto &name : names) {
            const auto &group=groups.at(name);
            vector<std::pair<uint64_t,uint64_t>> sorted;
            for (auto &entry : group.slots)
                if (entry.count>=3) sorted.emplace_back(entry.key,entry.count);
            std::sort(sorted.begin(), sorted.end());
            for (size_t i=0; i<sorted.size();) {
                size_t last=i+1;
                uint32_t right=sorted[i].first;
                while (last<sorted.size() && (sorted[last].first>>32)<=right) {
                    right=std::max(right, uint32_t(sorted[last].first));
                    ++last;
                }
                if (last-i>1) {
                    file << name << ' ';
                    for (size_t j=i; j<last; ++j) {
                        auto &v=sorted[j];
                        file << (v.first>>32) << ':' << uint32_t(v.first) << ':' << v.second << ' ';
                    }
                    file << '\n';
                }
                i=last;
            }
        }
        file.close();
    }

    void select(const char *path) {
        destination.assign(unique+1, UINT32_MAX);
        lines(path,[&](const char *p,const char *end) {
            const auto chr=next(p,end), strand=next(p,end);
            uint64_t a=number(next(p,end)), b=number(next(p,end));
            auto id=groups.at(chr.text()+":"+strand.text()).serial(key(a,b));
            destination[id]=rows++;
        });
        groups.clear();
    }

    void replay(uint64_t *matrix, size_t height, size_t first, size_t width) const {
        if (height!=rows || first>spans.size() || width>spans.size()-first)
            throw std::runtime_error("计数块与细化目录不符");
        vector<unsigned char> codes;
        for (size_t j=0;j<width;++j) {
            for (auto piece:spans[first+j]) {
                if (!piece.second) continue;
                codes.resize(piece.second);
                if (pread(fd,codes.data(),codes.size(),piece.first)!=ssize_t(codes.size()))
                    throw std::runtime_error("接头暂存未完整读回");
                uint64_t id=0;
                const unsigned char *p=codes.data(), *end=p+codes.size();
                while (p<end) {
                    uint64_t delta=decode(p,end);
                    id=(delta&1) ? id-(delta>>1)-1 : id+(delta>>1);
                    uint64_t n=decode(p,end);
                    auto row=destination.at(id);
                    if (row!=UINT32_MAX) matrix[size_t(row)*width+j]+=n;
                }
            }
        }
    }
};

// 每条染色体每条链独立。静态目录以起点的 4,096 bp 坐标区间定位一小段有序键，
// 键仍逐位比较，行号仍沿用 possible.tsv 或 refined 的原次序。
struct Directory {
    vector<std::pair<uint64_t,uint32_t>> items;
    vector<uint32_t> offsets;
    void seal() {
        std::sort(items.begin(),items.end());
        items.shrink_to_fit();
        size_t slots=(items.back().first >> 44)+1;
        offsets.resize(slots+1);
        for (size_t i=0;i<items.size();++i) {
            if (i && items[i-1].first==items[i].first)
                throw std::runtime_error("内含子索引重复");
            ++offsets[1+(items[i].first >> 44)];
        }
        for (size_t i=1;i<=slots;++i) offsets[i]+=offsets[i-1];
    }
    uint32_t find(uint64_t k) const {
        size_t slot=k>>44;
        if (slot+1>=offsets.size()) return UINT32_MAX;
        const size_t end=offsets[slot+1];
        for (size_t i=offsets[slot];i<end;++i) {
            if (items[i].first==k) return items[i].second;
            if (items[i].first>k) break;
        }
        return UINT32_MAX;
    }
};

struct Index {
    std::unordered_map<string,Directory> groups;
    size_t size=0;
    explicit Index(const char *path) {
        lines(path, [&](const char *p, const char *end) {
            const auto chr=next(p,end), strand=next(p,end);
            uint64_t a=number(next(p,end)), b=number(next(p,end));
            groups[chr.text()+":"+strand.text()].items.emplace_back(key(a,b),size++);
        });
        for (auto &g : groups) g.second.seal();
    }
    template<class Fn>
    void count(const vector<string> &paths, size_t begin, size_t end, Fn add) const {
        Reader reader;
        for (size_t j=begin; j<end; ++j) {
            const char *path=paths[j].c_str();
            string last;
            const Directory *dir=nullptr;
            scan(reader, path, true, [&](const string &name, uint64_t k, Word v) {
                if (last!=name) {
                    last=name;
                    auto it=groups.find(name);
                    dir=it==groups.end() ? nullptr : &it->second;
                }
                if (!dir) return;
                const uint32_t hit=dir->find(k);
                if (hit!=UINT32_MAX) add(size_t(hit)*paths.size()+j,number(v));
            });
        }
    }
};

// 低 8 位稠密保留，高位按输出块记录。超过 255 以及重复命中均不截断，
// 还原时与冻结脚本 np.add.at 的 uint32 无符号累加完全一致。
struct Counts {
    static constexpr size_t block=1024*1024;
    vector<uint8_t> low;
    using Overflow = vector<vector<std::pair<uint32_t,uint32_t>>>;
    vector<Overflow> high;
    Counts(size_t n, size_t workers) : low(n), high(workers, Overflow((n+block-1)/block)) {}
    void add(size_t worker, size_t i, uint64_t v) {
        if (v>UINT32_MAX) throw std::runtime_error("单条接头计数超出 uint32");
        uint32_t sum=uint32_t(v)+low[i];
        low[i]=uint8_t(sum);
        if (sum>=256) high[worker][i/block].emplace_back(i%block, sum & ~uint32_t(255));
    }
    void write(PyObject *file) {
        vector<uint32_t> buf(std::min(low.size(),size_t(block)));
        for (size_t k=0;k<high.front().size();++k) {
            size_t start=k*block, n=std::min(buf.size(),low.size()-start);
            std::copy_n(low.data()+start,n,buf.data());
            for (auto &worker:high)
                for (auto &v:worker[k]) buf[v.first]+=v.second;
            auto result=PyObject_CallMethod(file,"write","y#",buf.data(),Py_ssize_t(4*n));
            if (!result) throw std::runtime_error("分片写入失败");
            auto written=PyLong_AsSsize_t(result);
            Py_DECREF(result);
            if (written!=Py_ssize_t(4*n)) throw std::runtime_error("分片写入不完整");
        }
    }
};
}  // namespace junctions
