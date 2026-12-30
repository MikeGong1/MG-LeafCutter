// Python 只负责提供连续的数值缓冲。这里不依赖 NumPy C ABI。
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <libdeflate.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

#include "junctions.hpp"

namespace {
using std::size_t;
using std::vector;
struct Buffer {
    Py_buffer view;
    Buffer(PyObject *obj, const char *format, int ndim, bool write = false) {
        if (PyObject_GetBuffer(obj, &view, PyBUF_C_CONTIGUOUS | PyBUF_FORMAT |
                               (write ? PyBUF_WRITABLE : 0)) < 0)
            throw std::runtime_error("需要 C 连续矩阵");
        if (view.ndim != ndim || std::strcmp(view.format, format)) {
            PyBuffer_Release(&view);
            throw std::runtime_error("矩阵类型或维度不匹配");
        }
    }
    ~Buffer() { PyBuffer_Release(&view); }
    size_t size(int dim) const { return view.shape[dim]; }
    template<typename T> T *data() const { return static_cast<T *>(view.buf); }
};

template<PyObject *(*fn)(PyObject *)>
PyObject *invoke(PyObject *, PyObject *args) {
    try { return fn(args); }
    catch (const std::bad_alloc &) { return PyErr_NoMemory(); }
    catch (const std::exception &e) {
        if (!PyErr_Occurred()) PyErr_SetString(PyExc_ValueError, e.what());
        return nullptr;
    }
}

uint64_t bits(double v) {
    uint64_t u;
    std::memcpy(&u, &v, sizeof(u));
    return u;
}

// 只问是否已见足够多种比例。保留 FP64 全部位，哈希碰撞后仍要比对原值。
PyObject *distinct(PyObject *args) {
    PyObject *values;
    int minimum;
    if (!PyArg_ParseTuple(args, "Oi", &values, &minimum)) return nullptr;
    Buffer data(values, "d", 2);
    size_t rows = data.size(0), cols = data.size(1);
    size_t cap = 1;
    while (cap < size_t(minimum) * 2) cap *= 2;
    std::vector<uint64_t> keys(cap);
    std::vector<size_t> seen(cap, rows);
    PyObject *result = PyBytes_FromStringAndSize(nullptr, rows);
    if (!result) return nullptr;
    auto out = PyBytes_AS_STRING(result);
    for (size_t i = 0; i < rows; ++i) {
        const double *x = data.data<double>() + i*cols;
        int count = 0;
        for (size_t j = 0; j < cols && count < minimum; ++j) {
            const uint64_t u = x[j] == 0 ? 0 : bits(x[j]);
            size_t p = (((u ^ (u >> 32)) * UINT64_C(11400714819323198485)) >> 21) & (cap-1);
            while (seen[p] == i && keys[p] != u) p = (p+1) & (cap-1);
            if (seen[p] != i) {
                seen[p] = i;
                keys[p] = u;
                ++count;
            }
        }
        out[i] = count >= minimum;
    }
    return result;
}

// 同一个值的文本只由调用方指定的标量类型生成一次。原位保留正负零。
// 正态分位值会在所有样本中重复。连续存放带制表符的原始文本，
// 开放寻址表只存键和偏移，扩容时不重新生成或移动各项字符串。
struct Cache {
    struct Entry { uint64_t key; size_t offset, size; };
    vector<Entry> slots;
    std::string strings;
    size_t count = 0;

    Cache(): slots(1024) {}
    Entry &find(uint64_t key) {
        auto mask = slots.size()-1;
        size_t i = ((key ^ (key >> 32)) * UINT64_C(11400714819323198485) >> 21) & mask;
        while (slots[i].size && slots[i].key != key) i = (i+1) & mask;
        return slots[i];
    }
    void grow() {
        vector<Entry> old(slots.size()*2);
        slots.swap(old);
        for (auto e : old) if (e.size) find(e.key)=e;
    }
};
void free_cache(PyObject *o) {
    delete static_cast<Cache *>(PyCapsule_GetPointer(o, "leaf.text"));
}
PyObject *text_cache(PyObject *) {
    Cache *c = new Cache;
    auto result = PyCapsule_New(c, "leaf.text", free_cache);
    if (!result) delete c;
    return result;
}
PyObject *text_rows(PyObject *args) {
    PyObject *capsule, *scalar, *values, *heads;
    if (!PyArg_ParseTuple(args,"OOOO",&capsule,&scalar,&values,&heads)) return nullptr;
    auto cache = static_cast<Cache *>(PyCapsule_GetPointer(capsule, "leaf.text"));
    if (!cache) return nullptr;
    Buffer data(values, "d", 2);
    const double *x = data.data<double>();
    const size_t rows = data.size(0), cols = data.size(1);
    if (!PyList_Check(heads) || PyList_Size(heads) != Py_ssize_t(rows))
        throw std::runtime_error("表头与数值行数不符");
    std::string out;
    out.reserve(rows * (cols * 21 + 100));
    for (size_t i = 0; i < rows; ++i) {
        PyObject *prefix = PyList_GET_ITEM(heads,i);
        if (!PyBytes_Check(prefix)) throw std::runtime_error("行首应为 bytes");
        out.append(PyBytes_AS_STRING(prefix), PyBytes_GET_SIZE(prefix));
        for (size_t j = 0; j < cols; ++j) {
            double v = *x++;
            uint64_t u = bits(v);
            if (cache->count * 2 == cache->slots.size()) cache->grow();
            auto &e = cache->find(u);
            if (!e.size) {
                auto num = PyObject_CallFunction(scalar, "d", v);
                if (!num) return nullptr;
                auto str = PyObject_Str(num);
                Py_DECREF(num);
                if (!str) return nullptr;
                const char *s = PyUnicode_AsUTF8(str);
                if (!s) { Py_DECREF(str); return nullptr; }
                const auto start = cache->strings.size();
                cache->strings += '\t';
                cache->strings += s;
                e = {u, start, cache->strings.size()-start};
                ++cache->count;
                Py_DECREF(str);
            }
            out.append(cache->strings.data()+e.offset, e.size);
        }
        out += '\n';
    }
    return PyBytes_FromStringAndSize(out.data(), out.size());
}

void free_pool(PyObject *o) {
    delete static_cast<junctions::Pool *>(PyCapsule_GetPointer(o, "leaf.pool"));
}
PyObject *pool(PyObject *args) {
    PyObject *paths, *file;
    const char *out;
    int maxlen, workers=1;
    if (!PyArg_ParseTuple(args,"O!siO|i",&PyList_Type,&paths,&out,&maxlen,&file,&workers)) return nullptr;
    int fd=PyObject_AsFileDescriptor(file);
    if (fd<0) return nullptr;
    auto data=new junctions::Pool(paths,out,maxlen,fd,workers);
    auto obj=PyCapsule_New(data, "leaf.pool", free_pool);
    if (!obj) delete data;
    return obj;
}
PyObject *select_rows(PyObject *args) {
    PyObject *obj;
    const char *path;
    if (!PyArg_ParseTuple(args,"Os",&obj,&path)) return nullptr;
    auto data=static_cast<junctions::Pool *>(PyCapsule_GetPointer(obj, "leaf.pool"));
    if (!data) return nullptr;
    data->select(path);
    Py_RETURN_NONE;
}
PyObject *replay(PyObject *args) {
    PyObject *obj, *matrix;
    Py_ssize_t first;
    if (!PyArg_ParseTuple(args,"OnO",&obj,&first,&matrix)) return nullptr;
    auto data=static_cast<junctions::Pool *>(PyCapsule_GetPointer(obj, "leaf.pool"));
    if (!data) return nullptr;
    Buffer block(matrix,"L",2,true);
    data->replay(block.data<uint64_t>(),block.size(0),first,block.size(1));
    Py_RETURN_NONE;
}

void free_index(PyObject *o) {
    delete static_cast<junctions::Index *>(PyCapsule_GetPointer(o, "leaf.index"));
}
PyObject *make_index(PyObject *args) {
    const char *path;
    if (!PyArg_ParseTuple(args, "s", &path)) return nullptr;
    auto index = new junctions::Index(path);
    auto obj = PyCapsule_New(index, "leaf.index", free_index);
    if (!obj) { delete index; return nullptr; }
    return Py_BuildValue("Nn",obj,Py_ssize_t(index->size));
}
PyObject *count(PyObject *args) {
    PyObject *obj, *names, *out;
    int workers;
    if (!PyArg_ParseTuple(args,"OO!Oi",&obj,&PyList_Type,&names,&out,&workers)) return nullptr;
    auto index = static_cast<junctions::Index *>(PyCapsule_GetPointer(obj, "leaf.index"));
    if (!index) return nullptr;
    if (workers<1) throw std::runtime_error("工作线程数需要是正整数");
    vector<std::string> paths;
    for (Py_ssize_t j=0; j<PyList_Size(names); ++j) {
        const char *path=PyUnicode_AsUTF8(PyList_GET_ITEM(names,j));
        if (!path) return nullptr;
        paths.emplace_back(path);
    }
    // 列区间互不重叠，低位可直接写入；各线程的高位表在汇总写出时合并。
    size_t nt=std::max(size_t(1),std::min(size_t(workers),paths.size()));
    junctions::Counts counts(index->size * paths.size(),nt);
    auto run=[&](size_t t) {
        index->count(paths,paths.size()*t/nt,paths.size()*(t+1)/nt,
                     [&](size_t i,uint64_t n){ counts.add(t,i,n); });
    };
    vector<std::future<void>> jobs;
    for (size_t t=1;t<nt;++t) jobs.emplace_back(std::async(std::launch::async,run,t));
    run(0);
    for (auto &job:jobs) job.get();
    counts.write(out);
    Py_RETURN_NONE;
}

PyObject *parse_counts(PyObject *args) {
    PyObject *lines, *a, *b;
    if (!PyArg_ParseTuple(args,"O!OO",&PyList_Type,&lines,&a,&b)) return nullptr;
    Buffer num(a,"L",2,true), den(b,"L",2,true);
    const size_t rows = num.size(0), cols = num.size(1);
    if (rows != size_t(PyList_Size(lines)) || den.size(0) != rows || den.size(1) != cols)
        throw std::runtime_error("分子、分母和输入行数不符");
    for (size_t i=0; i<rows; ++i) {
        auto line=PyList_GET_ITEM(lines,i);
        if (!PyBytes_Check(line)) throw std::runtime_error("需要二进制计数行");
        const char *p = PyBytes_AS_STRING(line), *end = p + PyBytes_GET_SIZE(line);
        junctions::next(p,end);
        for (size_t j=0; j<cols; ++j) {
            auto v = junctions::pair_of(junctions::next(p,end),'/');
            num.data<uint64_t>()[i*cols+j] = v.first;
            den.data<uint64_t>()[i*cols+j] = v.second;
        }
        if (junctions::next(p,end).begin != end) throw std::runtime_error("计数行存在多余的样本列");
    }
    Py_RETURN_NONE;
}

inline void append_number(std::string &out, uint64_t n) {
    char buf[20], *p = buf+sizeof(buf);
    do { *--p = char('0'+n%10); n/=10; } while (n);
    out.append(p,buf+sizeof(buf)-p);
}

// 同一次格式化写出完整比例、纯分子和保留行，避免重新解压及拆分整份计数表。
PyObject *count_rows(PyObject *args) {
    PyObject *ids, *a, *b, *mask;
    if (!PyArg_ParseTuple(args,"O!OOO",&PyList_Type,&ids,&a,&b,&mask)) return nullptr;
    Buffer num(a,"L",2), den(b,"L",2), keep(mask,"?",1);
    const size_t rows = num.size(0), cols = num.size(1);
    if (rows != size_t(PyList_Size(ids)) || den.size(0) != rows || den.size(1) != cols ||
        keep.size(0) != rows) throw std::runtime_error("计数行数或列数不符");
    std::string ratios, counts, filtered;
    ratios.reserve(rows * cols * 8);
    counts.reserve(rows * cols * 4);
    for (size_t i=0; i<rows; ++i) {
        const size_t start = ratios.size();
        auto id = PyUnicode_AsUTF8(PyList_GET_ITEM(ids,i));
        if (!id) return nullptr;
        counts += id;
        ratios += id;
        for (size_t j=0; j<cols; ++j) {
            counts += ' ';
            size_t first = counts.size();
            append_number(counts, num.data<uint64_t>()[i*cols+j]);
            ratios += ' ';
            ratios.append(counts,first,counts.size()-first);
            ratios += '/';
            append_number(ratios, den.data<uint64_t>()[i*cols+j]);
        }
        ratios += '\n';
        counts += '\n';
        if (keep.data<unsigned char>()[i]) filtered.append(ratios,start,ratios.size()-start);
    }
    return Py_BuildValue("y#y#y#", ratios.data(),Py_ssize_t(ratios.size()),
                        counts.data(),Py_ssize_t(counts.size()),filtered.data(),Py_ssize_t(filtered.size()));
}

// 独立 gzip member 可直接串接。只在内存中放当前块和一个压缩缓冲。
PyObject *gzip_member(PyObject *args) {
    Py_buffer data;
    int level;
    if (!PyArg_ParseTuple(args, "y*i", &data, &level)) return nullptr;
    std::unique_ptr<libdeflate_compressor, decltype(&libdeflate_free_compressor)> compressor(
        libdeflate_alloc_compressor(level),libdeflate_free_compressor);
    if (!compressor) {
        PyBuffer_Release(&data);
        throw std::runtime_error("无法初始化 libdeflate");
    }
    std::vector<unsigned char> buf(libdeflate_gzip_compress_bound(compressor.get(),data.len));
    size_t n;
    Py_BEGIN_ALLOW_THREADS
    n = libdeflate_gzip_compress(compressor.get(), data.buf, data.len, buf.data(), buf.size());
    Py_END_ALLOW_THREADS
    PyBuffer_Release(&data);
    if (!n) throw std::runtime_error("gzip 压缩失败");
    return PyBytes_FromStringAndSize(reinterpret_cast<char *>(buf.data()),n);
}

// 按浮点数值顺序排列位模式，保留精确并列关系。第 [i,j) 名的两倍平均秩减二为 i+j-1。
PyObject *rank_normal(PyObject *args) {
    PyObject *values, *scores;
    if (!PyArg_ParseTuple(args,"OO",&values,&scores)) return nullptr;
    Buffer data(values,"d",1,true), table(scores,"d",1);
    size_t n=data.size(0);
    if (n==0 || n>UINT32_MAX || table.size(0)!=2*n-1)
        throw std::runtime_error("秩表尺寸与样本列不符");
    double *x=data.data<double>();
    const double *q=table.data<double>();
    vector<uint64_t> keys(n);
    vector<uint32_t> order(n), next(n);
    constexpr size_t radix=2048;
    uint32_t offset[6][radix] = {};
    for (size_t i=0;i<n;++i) {
        if (std::isnan(x[i])) {
            std::fill_n(x,n,std::numeric_limits<double>::quiet_NaN());
            Py_RETURN_NONE;
        }
        uint64_t u=x[i]==0 ? 0 : bits(x[i]);
        const uint64_t sign=UINT64_C(1)<<63;
        uint64_t k=(u&sign) ? ~u : u^sign;
        keys[i]=k;
        order[i]=i;
        for (int pass=0;pass<6;++pass)
            ++offset[pass][(k>>(11*pass)) & (radix-1)];
    }
    for (int pass=0;pass<6;++pass) {
        uint32_t *pos=offset[pass], sum=0;
        for (size_t j=0;j<radix;++j) {
            uint32_t count=pos[j];
            pos[j]=sum;
            sum+=count;
        }
        for (auto i : order)
            next[pos[(keys[i]>>(11*pass)) & (radix-1)]++]=i;
        order.swap(next);
    }
    for (size_t i=0;i<n;) {
        size_t j=i+1;
        while (j<n && keys[order[i]]==keys[order[j]]) ++j;
        const double v=q[i+j-1];
        while (i<j) x[order[i++]]=v;
    }
    Py_RETURN_NONE;
}

// 同一趟得到原始行和、非零样本数和完整簇分母。uint32 转 FP64 后按行次序累加。
PyObject *summary(PyObject *args) {
    PyObject *counts, *starts, *totals, *coverage, *sums;
    if (!PyArg_ParseTuple(args,"OOOOO",&counts,&starts,&totals,&coverage,&sums)) return nullptr;
    Buffer x(counts,"I",2), first(starts,"L",1), total(totals,"L",1,true),
           nz(coverage,"L",1,true), den(sums,"d",2,true);
    const size_t rows=x.size(0), cols=x.size(1), groups=first.size(0);
    if (total.size(0)!=rows || nz.size(0)!=rows || den.size(0)!=groups || den.size(1)!=cols ||
        !groups || *first.data<uint64_t>()!=0)
        throw std::runtime_error("计数矩阵与簇边界不符");
    for (size_t g=0; g<groups; ++g) {
        const size_t a=first.data<uint64_t>()[g], b=g+1==groups ? rows : first.data<uint64_t>()[g+1];
        if (a>=b || b>rows) throw std::runtime_error("簇边界错误");
        double *sum=den.data<double>()+g*cols;
        std::fill_n(sum,cols,0.);
        for (size_t i=a; i<b; ++i) {
            const uint32_t *v=x.data<uint32_t>()+i*cols;
            uint64_t z=0, n=0;
            for (size_t j=0; j<cols; ++j) {
                z+=v[j];
                n+=(v[j]!=0);
                sum[j]+=v[j];
            }
            total.data<uint64_t>()[i]=z;
            nz.data<uint64_t>()[i]=n;
        }
    }
    Py_RETURN_NONE;
}

// 从同源超集沿用冻结脚本的 >=30，保持文件内的染色体、簇和接头顺序。
PyObject *possible(PyObject *args) {
    using namespace junctions;
    const char *source, *dest;
    if (!PyArg_ParseTuple(args,"ss",&source,&dest)) return nullptr;
    std::ofstream out(dest);
    out.exceptions(std::ios::badbit | std::ios::failbit);
    size_t rows=0;
    lines(source,[&](const char *p,const char *end) {
        auto locus=next(p,end);
        auto name=locus.text();
        name.at(name.find(':'))='\t';
        while (p<end) {
            Word v=next(p,end);
            if (v.begin==v.end) break;
            const char *a=std::find(v.begin,v.end,':');
            if (a==v.end) throw std::runtime_error("接头坐标不完整");
            const char *b=std::find(a+1,v.end,':');
            if (b==v.end) throw std::runtime_error("接头计数不完整");
            if (number({b+1,v.end})<30) continue;
            out << name << '\t';
            out.write(v.begin,a-v.begin);
            out << '\t';
            out.write(a+1,b-a-1);
            out << '\n';
            ++rows;
        }
    });
    out.close();
    return PyLong_FromSize_t(rows);
}

PyObject *locate(PyObject *args) {
    using namespace junctions;
    PyObject *obj;
    const char *source;
    if (!PyArg_ParseTuple(args,"Os",&obj,&source)) return nullptr;
    auto index=static_cast<Index *>(PyCapsule_GetPointer(obj,"leaf.index"));
    if (!index) return nullptr;
    vector<uint32_t> rows;
    lines(source,[&](const char *p,const char *end) {
        const auto chr=next(p,end), strand=next(p,end);
        uint64_t a=number(next(p,end)), b=number(next(p,end));
        auto row=index->groups.at(chr.text()+":"+strand.text()).find(key(a,b));
        if (row==UINT32_MAX) throw std::runtime_error("细化接头缺少超集行号");
        rows.push_back(row);
    });
    return PyBytes_FromStringAndSize(reinterpret_cast<char *>(rows.data()),4*rows.size());
}

PyMethodDef methods[] = {
    {"possible", invoke<possible>, METH_VARARGS, nullptr},
    {"locate", invoke<locate>, METH_VARARGS, nullptr},
    {"summary", invoke<summary>, METH_VARARGS, nullptr},
    {"rank_normal", invoke<rank_normal>, METH_VARARGS, nullptr},
    {"gzip_member", invoke<gzip_member>, METH_VARARGS, nullptr},
    {"parse_counts", invoke<parse_counts>, METH_VARARGS, nullptr},
    {"count_rows", invoke<count_rows>, METH_VARARGS, nullptr},
    {"select_rows", invoke<select_rows>, METH_VARARGS, nullptr},
    {"replay", invoke<replay>, METH_VARARGS, nullptr},
    {"pool", invoke<pool>, METH_VARARGS, nullptr},
    {"index", invoke<make_index>, METH_VARARGS, nullptr},
    {"count", invoke<count>, METH_VARARGS, nullptr},
    {"distinct", invoke<distinct>, METH_VARARGS, nullptr},
    {"text_cache", invoke<text_cache>, METH_NOARGS, nullptr},
    {"text_rows", invoke<text_rows>, METH_VARARGS, nullptr},
    {nullptr, nullptr, 0, nullptr}
};
PyModuleDef module = {PyModuleDef_HEAD_INIT, "_leaf", nullptr, -1, methods, nullptr, nullptr, nullptr, nullptr};
}  // namespace
PyMODINIT_FUNC PyInit__leaf() { return PyModule_Create(&module); }
